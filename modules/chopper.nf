/*
========================================================================================
    MODULE : CHOPPER — Filtrage des reads par longueur et qualité
========================================================================================
    Chopper (successeur de NanoFilt) garde les reads dont :
      - la longueur est comprise entre min_length et max_length
      - le Q-score moyen est ≥ min_quality

    Pour du 16S full-length (~1 500 bp), la fenêtre 1 200 - 1 800 bp écarte
    les fragments tronqués et les chimères/concatémères trop longs.

    Sorties :
    - {sample_id}_filtered.fastq    → reads conservés (non compressé : fichier
                                      intermédiaire, rien n'est compressé entre
                                      les étapes du pipeline). L'en-tête de chaque
                                      read est réduit à son identifiant.
    - {sample_id}_chopper.log       → "Kept X reads out of Y reads"
========================================================================================
*/

process CHOPPER {

    tag "${sample_id}"
    label 'process_low'

    // Seul le log est publié : les reads filtrés contiennent encore l'hôte.
    // Les reads publiés sont ceux sans l'hôte (results/host_removed/).
    publishDir "${params.resultsdir}/chopper", mode: 'copy', pattern: "*_chopper.log"

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("${sample_id}_filtered.fastq"),    emit: reads
    tuple val(sample_id), path("${sample_id}_chopper.log"),       emit: log
    path "versions.yml",                                          emit: version

    // ─────────────────────────────────────────────────────────────────────────
    // LEÇON : Chopper lit directement les .fastq et .fastq.gz (option -i)
    // et écrit les reads conservés sur stdout. On ne les compresse pas : la
    // compression gzip (1 seul cœur) était l'étape la plus lente, et les
    // étapes suivantes lisent aussi bien un FASTQ non compressé.
    // Son bilan ("Kept X reads out of Y reads") part sur stderr : on le
    // redirige dans le fichier log.
    //
    // LEÇON : Dorado ajoute dans l'en-tête de chaque read ~6,5 Ko de balises
    // (qualité, canal, heure, modèle...) : 2/3 de la taille du FASTQ pour des
    // reads de ~1 500 bp. Aucune étape suivante ne s'en sert (NanoStat lit les
    // séquences et qualités ; minimap2, le filtre hôte et EMU n'utilisent que
    // l'identifiant) : awk ne garde que l'identifiant ($1 = texte avant le
    // premier espace ou tabulation), ce qui divise la taille par ~3.
    //
    // Un FASTQ d'entrée vide (barcode sans reads) n'est pas une erreur : on
    // produit un FASTQ vide pour que l'échantillon reste visible dans le
    // rapport avec 0 read, au lieu d'arrêter tout le run.
    //
    // LEÇON : ce garde ne regarde que le premier octet décompressé et ignore
    // les erreurs de gzip : seul, il prendrait une archive illisible pour un
    // barcode vide, et le run finirait en succès avec un échantillon à 0 read.
    // On teste donc d'abord l'archive entière (gzip -t), pour distinguer trois
    // états : illisible → erreur ; valide mais vide → 0 read ; valide → Chopper.
    // Un .gz de 0 octet n'est pas une archive valide (transfert interrompu).
    //
    // LEÇON : --threads 1 est volontaire. Avec plusieurs cœurs, Chopper garde les
    // mêmes reads mais les écrit dans un ordre qui change à chaque run ; or
    // SUBSAMPLE tire des reads d'après leur position dans le fichier : malgré sa
    // graine fixe, il tirait donc des reads différents d'un run à l'autre. Avec 1
    // cœur, l'ordre du FASTQ d'origine est conservé et le tirage est reproductible.
    // Le 2e cœur réservé au process (label process_low) sert à awk.
    //
    // LEÇON : la version affichée dans le rapport est lue dans le tag de l'image
    // Docker, et non avec "chopper --version" comme pour les autres outils :
    // Chopper 0.9.0 annonce "0.8.0" (numéro oublié par ses auteurs dans cette
    // version). Exemple : ".../chopper:0.9.0--hdcf5f25_0" → "0.9.0".
    // ─────────────────────────────────────────────────────────────────────────
    script:
    def image_tag = task.container.toString().replaceFirst(/@.*$/, '').tokenize(':').last()
    def version   = image_tag.replaceFirst(/--.*$/, '')
    """
    set -euo pipefail

    if [[ "${fastq}" == *.gz ]] && ! gzip -t "${fastq}" 2>/dev/null; then
        echo "ERREUR : ${fastq} n'est pas une archive gzip valide (transfert incomplet ?)" >&2
        exit 1
    fi

    if [[ "${fastq}" == *.gz ]]; then
        n_bytes=\$( (gzip -cd "${fastq}" 2>/dev/null || true) | head -c 1 | wc -c)
    else
        n_bytes=\$(head -c 1 "${fastq}" | wc -c)
    fi

    if [ "\$n_bytes" -eq 0 ]; then
        echo "Kept 0 reads out of 0 reads" > "${sample_id}_chopper.log"
        : > "${sample_id}_filtered.fastq"
    else
        chopper \\
            --quality ${params.min_quality} \\
            --minlength ${params.min_length} \\
            --maxlength ${params.max_length} \\
            --threads 1 \\
            --input "${fastq}" \\
            2> "${sample_id}_chopper.log" \\
            | awk 'NR % 4 == 1 { print \$1; next } { print }' \\
            > "${sample_id}_filtered.fastq"
    fi

    cat "${sample_id}_chopper.log" >&2

    echo "Chopper: \\"${version}\\"" > versions.yml
    """
}
