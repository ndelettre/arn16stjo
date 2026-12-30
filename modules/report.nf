/*
========================================================================================
    MODULE : REPORT — Rapport HTML unique du run
========================================================================================
    Rassemble les résultats de tous les échantillons dans un seul fichier HTML
    (script bin/report.py, style phyloreport, logo HPSJ) :
      - un cadre de résultats où l'on choisit l'échantillon : parcours des reads,
        qualité avant / après Chopper, contrôle interne, abondances relatives
      - des vues d'ensemble du run, repliées à l'ouverture : résumé, contrôle
        qualité NanoStat, abondances EMU de tous les échantillons
      - abondances par espèce / genre / famille : seuils (reads ET %)
        modifiables dans la page, export CSV

    Sortie :
    - rapport_16S.html (dans --outdir)
========================================================================================
*/

// Entoure une valeur d'apostrophes pour le shell (chemins avec espaces...)
// en échappant les apostrophes qu'elle pourrait contenir.
def shellQuote(value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process REPORT {

    label 'process_mono'

    publishDir "${params.outdir}", mode: 'copy'

    input:
    path result_files       // TSV NanoStat, hôte, sous-échantillonnage, EMU (tous échantillons)
    path versions           // versions.yml : versions des outils qui ont tourné
    path logo
    val spike_name          // nom du contrôle interne ('' si aucun)
    val spike_species       // espèces du contrôle, séparées par des virgules ('' si aucun)

    output:
    path "rapport_16S.html", emit: html

    // ─────────────────────────────────────────────────────────────────────────
    // LEÇON : une fonction (def shellQuote) déclarée dans le module peut être
    // utilisée dans le script du process.
    //
    // LEÇON : un conteneur Docker est à l'heure UTC, pas à celle de la machine.
    // Le décalage (ex. +01:00) est donc lu ici, par Nextflow, qui tourne hors du
    // conteneur, et transmis au script pour dater le rapport à l'heure locale.
    // ─────────────────────────────────────────────────────────────────────────
    script:
    def utc_offset = java.time.OffsetDateTime.now().format(java.time.format.DateTimeFormatter.ofPattern('xxx'))
    def run_params = [
        "Dossier FASTQ=${params.fastq_dir}",
        "Filtrage Chopper=${params.min_length}–${params.max_length} bp, Q ≥ ${params.min_quality}",
        "Génome hôte=${params.host_reference ?: 'aucun'}",
        "Base EMU=${params.emu_db}",
        "Reads analysés par EMU=${params.emu_max_reads ? "au plus ${params.emu_max_reads} par échantillon" : 'tous'}",
        "Contrôle interne=${spike_name ?: 'aucun'}",
    ].collect { item -> "--param ${shellQuote(item)}" }.join(' ')
    """
    report.py \\
        --input-dir . \\
        --output rapport_16S.html \\
        --logo "${logo}" \\
        --version ${shellQuote(workflow.manifest.version)} \\
        --utc-offset="${utc_offset}" \\
        --spike-name ${shellQuote(spike_name)} \\
        --spike-species ${shellQuote(spike_species)} \\
        --max-reads ${params.emu_max_reads} \\
        --min-reads 200 \\
        --min-pct 1 \\
        --versions "${versions}" \\
        ${run_params}
    """
}
