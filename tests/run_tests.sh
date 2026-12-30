#!/usr/bin/env bash
# =============================================================================
# run_tests.sh — Tests du pipeline complet sur le jeu synthétique (tests/data/)
# =============================================================================
# Lance le pipeline dans plusieurs situations et vérifie le résultat de chacune.
# Tout est écrit dans un dossier temporaire, supprimé à la fin si tout passe.
#
# Usage :
#   tests/run_tests.sh                      # images Docker de nextflow.config
#   tests/run_tests.sh -c ma_config.config  # options ajoutées à "nextflow run"
#
# LEÇON : le script utilise la commande "nextflow" du PATH. Pour tester avec une
# autre version : NEXTFLOW=/chemin/vers/nextflow tests/run_tests.sh
# =============================================================================
set -euo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
DATA="$REPO/tests/data"
NEXTFLOW=${NEXTFLOW:-nextflow}
EXTRA_ARGS=("$@")
WORK=$(mktemp -d)
echo "Dossier des tests : $WORK"

# Fuseau différent de celui des conteneurs (UTC) : l'heure du rapport doit être
# celle de la machine qui lance le pipeline.
export TZ=Asia/Tokyo

fail() {
    echo "ÉCHEC : $1" >&2
    [ -f "$WORK/$SCENARIO/run.log" ] && tail -40 "$WORK/$SCENARIO/run.log" >&2
    echo "Fichiers conservés dans $WORK" >&2
    exit 1
}

# Lance le pipeline dans son propre dossier ; renvoie le code de sortie de
# Nextflow (un échec est le résultat attendu de certains scénarios).
run_pipeline() {
    SCENARIO=$1; shift
    echo "== $SCENARIO"
    mkdir -p "$WORK/$SCENARIO"
    (cd "$WORK/$SCENARIO" && "$NEXTFLOW" run "$REPO" -profile test -ansi-log false \
        ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"} "$@" > run.log 2>&1)
}

check_results() {
    python3 "$REPO/tests/check_results.py" --results "$WORK/$SCENARIO/results" \
        --output "$WORK/$SCENARIO/output" "$@" || fail "résultats inattendus"
}

# ── Le profil test se termine et donne les résultats attendus ────────────────
run_pipeline profil_test || fail "le run devait réussir"
check_results

# ── Reproductibilité : un second run identique donne exactement les mêmes
# reads tirés au hasard et les mêmes tables EMU ───────────────────────────────
run_pipeline profil_test_bis || fail "le run devait réussir"
for sample in barcode01 barcode02; do
    first=$(find "$WORK/profil_test/work" -type f -name "${sample}_emu_input.fastq")
    second=$(find "$WORK/profil_test_bis/work" -type f -name "${sample}_emu_input.fastq")
    cmp -s "$first" "$second" || fail "reads tirés différents entre deux runs ($sample)"
done
diff -r "$WORK/profil_test/results/emu" "$WORK/profil_test_bis/results/emu" -x '*.log' > /dev/null \
    || fail "tables EMU différentes entre deux runs"
echo "  ok : mêmes reads tirés et mêmes tables EMU"

# ── Avec un génome hôte et tous les reads (pas de tirage au hasard) ──────────
# Vérifie aussi la compression des reads publiés et le ménage dans work/.
run_pipeline avec_hote --host_reference "$DATA/host/mini_hote.fa" --emu_max_reads 0 \
    || fail "le run devait réussir"
check_results --host --all-reads
left=$(find "$WORK/$SCENARIO/work" -type f \( -name '*_filtered.fastq' -o -name '*_nohost.fastq' -o -name 'host.mmi' \))
[ -z "$left" ] || fail "fichiers intermédiaires non supprimés : $left"
echo "  ok : fichiers intermédiaires supprimés"

# ── C1 : une archive gzip corrompue arrête le run avec un message clair ───────
# (le barcode vide mais valide, barcode03, est vérifié par les scénarios
# précédents : 0 read, sans arrêter le run)
for corrupted in illisible tronque; do
    mkdir -p "$WORK/fastq_$corrupted"
    cp "$DATA/fastq/barcode01.fastq.gz" "$DATA/fastq_corrompu/$corrupted.fastq.gz" "$WORK/fastq_$corrupted/"
    if run_pipeline "archive_$corrupted" --fastq_dir "$WORK/fastq_$corrupted"; then
        fail "le run devait échouer"
    fi
    grep -q "ERREUR : $corrupted.fastq.gz n'est pas une archive gzip valide" "$WORK/$SCENARIO/run.log" \
        || fail "message d'erreur attendu absent"
    echo "  ok : run arrêté avec le message attendu"
done

# ── R8 : souche du contrôle interne absente de la base EMU ───────────────────
# La base est modifiée : Truepera radiovictrix n'y figure plus comme espèce,
# mais une ligne au champ espèce vide porte ce nom dans la colonne suivante.
# L'avertissement doit apparaître. "-preview" exécute main.nf sans lancer les tâches.
cp -r "$DATA/emu_db" "$WORK/emu_db_r8"
sed 's/\tTruepera radiovictrix\t/\t\tTruepera radiovictrix\t/' "$DATA/emu_db/taxonomy.tsv" > "$WORK/emu_db_r8/taxonomy.tsv"
run_pipeline base_incomplete -preview --emu_db "$WORK/emu_db_r8" || fail "le run devait réussir"
grep -q "Contrôle interne : 'Truepera radiovictrix' est absente" "$WORK/$SCENARIO/run.log" \
    || fail "avertissement attendu absent"
[ "$(grep -c "est absente de la base EMU" "$WORK/$SCENARIO/run.log")" -eq 1 ] || fail "avertissement en trop"
echo "  ok : souche absente signalée malgré un champ espèce vide"

# ── C9 : une suppression impossible est signalée, sans arrêter le run ────────
# Un dossier non vide ne peut pas être supprimé par delete() : il remplace ici
# un fichier protégé.
SCENARIO=suppression_impossible
echo "== $SCENARIO"
mkdir -p "$WORK/$SCENARIO/protege" && touch "$WORK/$SCENARIO/protege/fichier"
cat > "$WORK/$SCENARIO/test.nf" <<EOF
include { DELETE_INTERMEDIATE } from '$REPO/modules/delete_intermediate.nf'
include { HOST_INDEX_CLEANUP  } from '$REPO/modules/host_index_cleanup.nf'
workflow {
    DELETE_INTERMEDIATE(channel.of(tuple('s1', file("$WORK/$SCENARIO/protege"))))
    HOST_INDEX_CLEANUP(file("$WORK/$SCENARIO/protege"), true)
}
EOF
(cd "$WORK/$SCENARIO" && "$NEXTFLOW" run test.nf -ansi-log false > run.log 2>&1) || fail "le run devait réussir"
[ "$(grep -c "NON supprimé" "$WORK/$SCENARIO/run.log")" -eq 2 ] || fail "avertissements attendus absents"
echo "  ok : suppressions impossibles signalées"

rm -rf "$WORK"
echo "Tous les tests du pipeline passent."
