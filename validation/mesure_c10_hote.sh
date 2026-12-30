#!/usr/bin/env bash
# =============================================================================
# mesure_c10_hote.sh — Que sont les reads retirés comme "hôte" ? (constat C10)
# =============================================================================
# HOST_FILTER retire un read dès qu'un alignement sur le génome de l'hôte couvre
# au moins 50 % de sa longueur, sans condition sur la qualité d'alignement
# (MAPQ). Ce script mesure, sur un run réel, si des reads BACTÉRIENS sont ainsi
# retirés à tort. Il ne modifie ni le pipeline ni ses résultats.
#
# Pour chaque FASTQ :
#   1. même filtrage Chopper et même alignement minimap2 que le pipeline ;
#   2. même critère de retrait ; on note la meilleure MAPQ de chaque read retiré ;
#   3. les reads retirés sont alignés sur la base 16S d'EMU : un read qui s'y
#      aligne sur au moins 50 % de sa longueur est probablement bactérien.
#
# Usage (Docker nécessaire, mêmes images que le pipeline) :
#   validation/mesure_c10_hote.sh DOSSIER_FASTQ GENOME_HOTE BASE_EMU DOSSIER_SORTIE
# Exemple :
#   validation/mesure_c10_hote.sh /data/run42/fastq \
#       /data/databases/host/GRCh38.fa.gz \
#       /data/databases/emu_db/emu_db_mar2026 ~/mesure_c10
#
# Sorties :
#   resume_c10.tsv         par échantillon et classe de MAPQ : reads retirés,
#                          dont reads qui s'alignent sur du 16S bactérien
#   reads_a_examiner.tsv   un read par ligne : ceux qui s'alignent sur du 16S
#                          (identifiant, MAPQ, parts alignées ; aucune séquence)
#
# LEÇON : les reads retirés sont des séquences HUMAINES de patients. Ils ne sont
# écrits que dans un dossier temporaire de DOSSIER_SORTIE, supprimé à la fin
# même en cas d'erreur (trap).
#
# Réglages modifiables : THREADS (10), MIN_LENGTH, MAX_LENGTH, MIN_QUALITY.
# SANS_DOCKER=1 utilise les outils installés sur la machine (tests).
# =============================================================================
set -euo pipefail

[ $# -eq 4 ] || { sed -n '18,26p' "$0" >&2; exit 1; }
FASTQ_DIR=$(realpath "$1"); HOST=$(realpath "$2"); EMU_DB=$(realpath "$3")
mkdir -p "$4"; OUT=$(realpath "$4")
THREADS=${THREADS:-10}
MIN_LENGTH=${MIN_LENGTH:-1200}; MAX_LENGTH=${MAX_LENGTH:-1800}; MIN_QUALITY=${MIN_QUALITY:-10}

# Mêmes images que nextflow.config
CHOPPER_IMAGE=quay.io/biocontainers/chopper:0.9.0--hdcf5f25_0
MINIMAP2_IMAGE=staphb/minimap2:2.31

TMP=$(mktemp -d "$OUT/tmp.XXXXXX")
trap 'rm -rf "$TMP"' EXIT

run() {   # run IMAGE commande... (les dossiers sont montés au même chemin)
    local image=$1; shift
    if [ -n "${SANS_DOCKER:-}" ]; then "$@"; return; fi
    docker run --rm -u "$(id -u):$(id -g)" -v "$FASTQ_DIR:$FASTQ_DIR:ro" -v "$(dirname "$HOST"):$(dirname "$HOST"):ro" \
        -v "$EMU_DB:$EMU_DB:ro" -v "$TMP:$TMP" -w "$TMP" "$image" "$@"
}

INDEX=$HOST
if [[ "$HOST" != *.mmi ]]; then
    echo "Index du génome hôte..." >&2
    INDEX="$TMP/host.mmi"
    run "$MINIMAP2_IMAGE" minimap2 -x map-ont -t "$THREADS" -d "$INDEX" "$HOST" 2> "$TMP/index.log"
fi

printf 'sample\tclasse_mapq\treads_filtres\treads_retires\tdont_16S_bacterien\n' > "$OUT/resume_c10.tsv"
printf 'sample\tread\tmapq_hote\tpart_alignee_hote\tidentite_hote\tpart_alignee_16S\tidentite_16S\ttaxid_16S\n' > "$OUT/reads_a_examiner.tsv"

shopt -s nullglob
for fastq in "$FASTQ_DIR"/*.fastq "$FASTQ_DIR"/*.fastq.gz "$FASTQ_DIR"/*.fq "$FASTQ_DIR"/*.fq.gz; do
    sample=$(basename "$fastq" | sed -E 's/\.(fastq|fq)(\.gz)?$//')
    echo "$sample..." >&2
    if [[ "$fastq" == *.gz ]]; then first=$( (gzip -cd "$fastq" || true) | head -c 1 | wc -c); else first=$(head -c 1 "$fastq" | wc -c); fi
    [ "$first" -gt 0 ] || { echo "  aucun read" >&2; continue; }

    run "$CHOPPER_IMAGE" chopper --quality "$MIN_QUALITY" --minlength "$MIN_LENGTH" --maxlength "$MAX_LENGTH" \
        --threads 2 --input "$fastq" 2> "$TMP/chopper.log" \
        | awk 'NR % 4 == 1 { print $1; next } { print }' > "$TMP/filtered.fastq"
    n_filtered=$(awk 'END { print int(NR / 4) }' "$TMP/filtered.fastq")

    # Reads retirés : même critère que HOST_FILTER ; meilleure MAPQ de chacun.
    # Colonnes PAF : $10/$11 = bases identiques / longueur de l'alignement, $12 = MAPQ.
    run "$MINIMAP2_IMAGE" minimap2 -x map-ont --secondary=no -t "$THREADS" "$INDEX" "$TMP/filtered.fastq" 2> /dev/null \
        | awk -F'\t' -v OFS='\t' '($4 - $3) >= 0.5 * $2 {
              if (!($1 in q) || $12 > q[$1]) { q[$1] = $12; cov[$1] = ($4 - $3) / $2; id[$1] = $10 / $11 } }
              END { for (r in q) print r, q[r], cov[r], id[r] }' > "$TMP/removed.tsv"

    # Ces reads ressemblent-ils à du 16S bactérien ?
    awk -v ids="$TMP/removed.tsv" 'BEGIN { while ((getline line < ids) > 0) { split(line, f, "\t"); h[f[1]] = 1 } }
        NR % 4 == 1 { keep = (substr($1, 2) in h) } keep { print }' "$TMP/filtered.fastq" > "$TMP/removed.fastq"
    : > "$TMP/rrna.tsv"
    if [ -s "$TMP/removed.fastq" ]; then
        run "$MINIMAP2_IMAGE" minimap2 -x map-ont --secondary=no -t "$THREADS" "$EMU_DB/species_taxid.fasta" "$TMP/removed.fastq" 2> /dev/null \
            | awk -F'\t' -v OFS='\t' '($4 - $3) >= 0.5 * $2 && ($4 - $3) / $2 > cov[$1] {
                  cov[$1] = ($4 - $3) / $2; id[$1] = $10 / $11; split($6, t, ":"); tax[$1] = t[1] }
                  END { for (r in cov) print r, cov[r], id[r], tax[r] }' > "$TMP/rrna.tsv"
    fi

    awk -F'\t' -v OFS='\t' -v s="$sample" -v total="$n_filtered" -v rrna="$TMP/rrna.tsv" -v detail="$OUT/reads_a_examiner.tsv" '
        BEGIN {
            while ((getline line < rrna) > 0) { split(line, f, "\t"); b[f[1]] = sprintf("%.2f\t%.3f\t%s", f[2], f[3], f[4]) }
            n = split("0|1-9|10-29|30-60", name, "|")
        }
        {
            c = ($2 == 0) ? 1 : ($2 < 10) ? 2 : ($2 < 30) ? 3 : 4
            removed[c]++
            if ($1 in b) { bact[c]++; printf "%s\t%s\t%d\t%.2f\t%.3f\t%s\n", s, $1, $2, $3, $4, b[$1] >> detail }
        }
        END { for (c = 1; c <= n; c++) print s, name[c], total, removed[c] + 0, bact[c] + 0 }
      ' "$TMP/removed.tsv" >> "$OUT/resume_c10.tsv"
done

echo; echo "Total par classe de MAPQ :"
awk -F'\t' -v OFS='\t' 'NR > 1 { if (!($2 in r)) order[++n] = $2; r[$2] += $4; b[$2] += $5 }
    END { print "classe_mapq", "reads_retires", "dont_16S_bacterien"; for (i = 1; i <= n; i++) print order[i], r[order[i]], b[order[i]] }' "$OUT/resume_c10.tsv"
echo; echo "Détail : $OUT/resume_c10.tsv et $OUT/reads_a_examiner.tsv"
