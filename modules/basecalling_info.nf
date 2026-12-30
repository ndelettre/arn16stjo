/*
========================================================================================
    MODULE : BASECALLING_INFO — Traçabilité du basecalling
========================================================================================
    Relève dans les en-têtes des FASTQ bruts le modèle de basecalling, le run,
    la flow cell, le nombre de canaux et les dates du premier et du dernier read
    (script bin/basecalling_info.py). Chopper réduit ensuite les en-têtes à
    l'identifiant : sans ce relevé, les FASTQ publiés dans results/host_removed/
    ne permettraient plus de savoir avec quel modèle ils ont été produits.

    Le relevé est un résumé par échantillon ; le canal et l'heure de CHAQUE read
    ne sont conservés que dans les fichiers de MinKNOW.

    Sorties :
    - {sample_id}_basecalling.tsv → sample | basecall_model | flow_cell | run_id |
                                    reads | channels | first_read | last_read
                                    (une ligne par run et modèle trouvés)
========================================================================================
*/

process BASECALLING_INFO {

    tag "${sample_id}"
    label 'process_mono'

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("${sample_id}_basecalling.tsv"), emit: stats

    script:
    """
    basecalling_info.py \\
        --input "${fastq}" \\
        --sample "${sample_id}" \\
        --output "${sample_id}_basecalling.tsv"
    """
}
