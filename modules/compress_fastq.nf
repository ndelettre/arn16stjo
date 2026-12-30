/*
========================================================================================
    MODULE : COMPRESS_FASTQ — Compression des FASTQ conservés en fin de chaîne
========================================================================================
    Les FASTQ circulent NON compressés entre les étapes du pipeline : compresser
    puis décompresser à chaque étape (gzip, 1 seul cœur) était l'étape la plus
    lente. Seuls les fichiers conservés dans results/ sont compressés, ici, avec
    pigz (gzip multi-cœurs, 4 cœurs), dans une tâche séparée qui tourne en
    parallèle d'EMU sans le retarder.

    Utilisé pour les reads sans l'hôte (results/host_removed/).

    Sorties :
    - {nom du FASTQ}.gz → copie compressée, publiée
========================================================================================
*/

process COMPRESS_FASTQ {

    tag "${sample_id}"
    label 'process_compress'

    // LEÇON : mode 'move' déplace le fichier vers results/ au lieu de le
    // copier : il n'existe jamais en double sur le disque.
    //
    // ATTENTION : la sortie "fastq_gz" ne doit être LUE par aucun process. Une
    // fois déplacé, le fichier n'est plus dans work/ et l'étape qui le lirait
    // échouerait avec une erreur « fichier introuvable » difficile à comprendre.
    // main.nf s'en sert uniquement comme signal de fin (.join() avant
    // CLEANUP_NOHOST, qui ne garde que le chemin du FASTQ non compressé).
    // Pour lire ce .gz dans une future étape, passer d'abord en mode 'copy'.
    publishDir "${params.resultsdir}/host_removed", mode: 'move', pattern: "*.gz"

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("${fastq}.gz"), emit: fastq_gz
    path "versions.yml",                       emit: version

    // LEÇON : -c écrit sur la sortie standard : le FASTQ d'entrée (un lien vers
    // le fichier de l'étape précédente) n'est ni modifié ni supprimé.
    //
    // versions.yml : version annoncée par le programme qui vient de tourner. Ces
    // petits fichiers sont réunis en un seul par main.nf (results/versions.yml).
    script:
    """
    pigz -p ${task.cpus} -c "${fastq}" > "${fastq}.gz"

    echo "pigz: \\"\$(pigz --version 2>&1 | awk '{ print \$NF }')\\"" > versions.yml
    """
}
