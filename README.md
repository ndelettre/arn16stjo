# ARN16StJo

Pipeline Nextflow d'analyse du **16S full-length** séquencé sur **Oxford Nanopore** (R10.4.1), avec classification taxonomique par [EMU](https://github.com/treangenlab/emu) — compatible **EPI2ME Desktop**.

> 🚧 Pipeline en cours de développement. Version actuelle : **0.5.0** (QC, retrait de l'hôte, classification EMU, rapport HTML).

## Description

Le pipeline prend en entrée des reads déjà basecallés et démultiplexés (un FASTQ par échantillon, amorces et adaptateurs retirés), par exemple issus du *Microbial Amplicon Barcoding Kit 24 V14*.

### Workflow

```
FASTQ ─┬─ NANOSTAT (reads bruts)
       └─ CHOPPER (longueur + qualité) ─┬─ NANOSTAT (reads filtrés)
                                        └─ HOST_FILTER (alignement sur l'hôte, reads hôte comptés et retirés)
                                           └─ SUBSAMPLE (≤ 20 000 reads) → EMU_ABUNDANCE ─┬─ EMU_COMBINE (espèce / genre / famille)
                                                             └─ SPIKE_IN (contrôle interne Zymo)
                                                                          ↓
                                              REPORT (rapport HTML unique, tous échantillons)

HOST_INDEX (index du génome hôte, une fois au début) ──→ HOST_FILTER ──→ HOST_INDEX_CLEANUP (suppression de l'index)
                                                         └─→ COMPRESS_FASTQ (pigz, copie publiée des reads sans l'hôte)
```

Étapes :

| Étape | Contenu | Statut |
|---|---|---|
| 1 | QC : NanoStat → Chopper → NanoStat | ✅ |
| 2 | Comptage et retrait des reads de l'hôte (minimap2, GRCh38 par défaut) | ✅ |
| 3 | Classification EMU (base rrnDB 5.10 + NCBI mars 2026 par défaut), contrôle interne Zymo | ✅ |
| 4 | Rapport HTML unique (QC, hôte, contrôle interne, abondances) | ✅ |
| 5 | Mode recherche optionnel (diversité alpha/bêta, export phyloseq) | ⏳ |

## Prérequis

- [Nextflow](https://www.nextflow.io/) ≥ 22.10.0 (EPI2ME Desktop fournit le sien)
- [Docker](https://www.docker.com/)
- Génome de l'hôte (GRCh38 par défaut, ~0,9 Go compressé)
- Base EMU (~180 Mo)

### Téléchargement des bases de données

```bash
# Génome humain GRCh38 (version "no-alt analysis set", recommandée pour l'alignement)
sudo mkdir -p /data/databases/host && sudo chown $USER /data/databases/host
wget -O /data/databases/host/GRCh38.fa.gz \
    https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz

# Base EMU : rrnDB v5.10 + NCBI mars 2026 (fournie dans le dépôt GitHub d'EMU)
sudo mkdir -p /data/databases/emu_db && sudo chown $USER /data/databases/emu_db
cd /data/databases/emu_db
wget https://github.com/treangenlab/emu/raw/master/emu_database/emu_db_mar2026.zip
unzip emu_db_mar2026.zip && rm emu_db_mar2026.zip
# → /data/databases/emu_db/emu_db_mar2026/{species_taxid.fasta, taxonomy.tsv}
```

> ⚠️ **Chemins à adapter.** `/data/databases/...` est l'emplacement des bases sur la station de travail du laboratoire, et la valeur par défaut des paramètres `--host_reference` et `--emu_db`. Si vos bases sont ailleurs, indiquez leur chemin au lancement, dans le formulaire d'EPI2ME ou en ligne de commande :
>
> ```bash
> nextflow run ndelettre/arn16stjo \
>     --fastq_dir /chemin/vers/fastq \
>     --host_reference /mes/bases/GRCh38.fa.gz \
>     --emu_db /mes/bases/emu_db_mar2026
> ```
>
> Il n'est pas nécessaire de modifier `nextflow.config`. Le pipeline s'arrête dès le démarrage, avec un message explicite, si le génome de l'hôte ou la base EMU est introuvable. Pour lancer sans retrait de l'hôte : `--host_reference false`.

Le génome de l'hôte peut être fourni :
- en **FASTA** : il est indexé une fois au début de chaque run (quelques minutes, ~10-15 Go de RAM). L'index (~7 Go) est écrit dans le dossier de travail de Nextflow, puis **supprimé dès que tous les échantillons sont alignés** ;
- déjà indexé en **`.mmi`** (`minimap2 -x map-ont -d GRCh38.mmi GRCh38.fa.gz`) : il est utilisé tel quel et n'est jamais supprimé.

## Installation

### Via EPI2ME Desktop

1. Ouvrir EPI2ME Desktop
2. **Workflows** → **Import workflow** → `https://github.com/ndelettre/arn16stjo`
3. Ou **Import Local Workflow** → sélectionner ce dossier

> ⚠️ Le nom du dépôt et `manifest.name` doivent rester **en minuscules** : EPI2ME Desktop
> cherche le workflow dans un dossier au nom converti en minuscules, alors que `nextflow pull`
> garde la casse de l'URL. Avec des majuscules, l'import échoue (« Error refreshing workflow config »).

### En ligne de commande

```bash
nextflow run ndelettre/arn16stjo \
    --fastq_dir /chemin/vers/fastq \
    --spike_in spike_in_I
```

## Données d'entrée

Un dossier contenant **un fichier FASTQ par échantillon** (`.fastq`, `.fq`, `.fastq.gz` ou `.fq.gz`).
Le nom de l'échantillon est le nom du fichier sans l'extension :

| Fichier | Échantillon |
|---|---|
| `patient01.fastq.gz` | `patient01` |
| `temoin_neg.fq` | `temoin_neg` |
| `run2.barcode05.fastq` | `run2.barcode05` |

Les témoins (négatif, positif) sont traités comme des échantillons.
Deux fichiers donnant le même nom d'échantillon (ex. `S1.fastq` et `S1.fastq.gz`) arrêtent le pipeline avec un message d'erreur.

## Paramètres

| Paramètre | Défaut | Description |
|---|---|---|
| `--fastq_dir` | *(obligatoire)* | Dossier contenant les FASTQ |
| `--min_length` | `1200` | Longueur minimale des reads (bp) |
| `--max_length` | `1800` | Longueur maximale des reads (bp) |
| `--min_quality` | `10` | Q-score moyen minimal des reads |
| `--host_reference` | `/data/databases/host/GRCh38.fa.gz` (à adapter) | Génome de l'hôte (FASTA ou `.mmi`) ; vide ou `false` = étape ignorée |
| `--emu_db` | `/data/databases/emu_db/emu_db_mar2026` (à adapter) | Dossier de la base EMU |
| `--emu_max_reads` | `20000` | Reads analysés par EMU au maximum, tirés au hasard (0 = tous) |
| `--emu_min_abundance` | `0.0001` | Option `--min-abundance` d'EMU ; **sans effet sur les tables et le rapport** (voir « Limite de détection ») |
| `--emu_keep_read_assignments` | `false` | Table d'attribution read → espèce |
| `--emu_output_unclassified` | `false` | FASTQ des reads non classés |
| `--spike_in` | `aucun` | Contrôle interne : `aucun`, `spike_in_I` (D6320) ou `spike_in_II` (D6321) |
| `--outdir` | `output` | Dossier des rapports |
| `--resultsdir` | `results` | Dossier des résultats |

### Contrôle interne ZymoBIOMICS

| Valeur | Contrôle | Souches attendues |
|---|---|---|
| `spike_in_I` | Spike-in Control I (D6320, High Microbial Load) | *Imtechella halotolerans*, *Allobacillus halotolerans* |
| `spike_in_II` | Spike-in Control II (D6321, Low Microbial Load) | *Truepera radiovictrix*, *I. halotolerans*, *A. halotolerans* |

Ces trois espèces sont présentes dans la base EMU de mars 2026. Le pipeline vérifie au démarrage qu'elles sont dans la base utilisée et affiche un avertissement sinon.

## Sorties

```
results/
├── nanostat/
│   ├── {échantillon}_raw_nanostat.tsv          # QC avant filtrage
│   └── {échantillon}_filtered_nanostat.tsv     # QC après filtrage
├── chopper/
│   └── {échantillon}_chopper.log               # "Kept X reads out of Y reads"
├── host/
│   └── host_summary.tsv                        # reads hôte par échantillon (nombre et %)
├── host_removed/
│   └── {échantillon}_nohost.fastq.gz           # reads filtrés, sans l'hôte (compressés par pigz)
└── emu/
    ├── emu-combined-{species,genus,family}.tsv         # abondances relatives, tous échantillons
    ├── emu-combined-{species,genus,family}-counts.tsv  # nombres de reads estimés
    ├── emu_reads_summary.tsv                   # reads sans l'hôte / reads analysés par EMU
    ├── spike_in_counts.tsv                     # reads du contrôle interne par échantillon
    └── per_sample/
        ├── {échantillon}_rel-abundance.tsv     # sortie EMU (abondance, lignée, reads estimés)
        ├── {échantillon}_emu.log
        ├── {échantillon}_read-assignment-distributions.tsv   # option
        └── {échantillon}_{unmapped,unclassified_mapped,filtered_mapped}.fastq.gz  # option
results/versions.yml                            # versions des outils qui ont tourné
output/
├── rapport_16S.html                            # rapport du run (voir ci-dessous)
├── pipeline_report.html                        # ressources utilisées par tâche
└── pipeline_timeline.html                      # chronologie d'exécution
```

Points à connaître :
- **Aucune compression entre les étapes** : les FASTQ circulent non compressés entre Chopper, le retrait de l'hôte, le sous-échantillonnage et EMU (compresser/décompresser à chaque étape avec gzip, sur 1 cœur, était l'étape la plus lente). Seuls les FASTQ conservés (`results/host_removed/`) sont compressés, à la fin, par **pigz sur 4 cœurs**, dans une tâche qui tourne en parallèle d'EMU, puis déplacés (pas de copie en double).
- **En-têtes des reads réduits à l'identifiant** dès Chopper : Dorado y ajoute ~6,5 Ko de balises par read (2/3 de la taille du FASTQ), inutiles pour la suite. Les FASTQ publiés dans `results/host_removed/` n'ont donc que l'identifiant des reads. Le modèle de basecalling, le run, le canal et l'heure de chaque read ne sont conservés que dans les fichiers de MinKNOW.
- **Ménage automatique de `work/`** : la sortie de Chopper est supprimée dès que NanoStat et le retrait de l'hôte l'ont lue, et les reads sans l'hôte dès qu'ils ont été compressés et analysés par EMU (comme l'index du génome hôte). Avec `--emu_max_reads 0`, EMU lit directement les reads sans l'hôte, sans copie. Conséquence : une relance avec `-resume` recalcule ces étapes.
- **Reads hôte** : chaque échantillon est aligné séparément sur l'index du génome (10 cœurs par alignement, 2 en parallèle, chacun chargeant ~7-8 Go d'index en RAM). Un read est compté comme hôte si son alignement couvre au moins 50 % de sa longueur. L'index construit pendant le run étant supprimé à la fin, une relance avec `-resume` le reconstruit et refait les alignements sur l'hôte.
- **Lignes non classées** : dans les tables EMU, `unmapped` = reads sans alignement sur la base 16S ; `mapped_filtered` et `mapped_unclassified` = reads alignés mais non attribués. Dans les tables `emu-combined-*`, ces reads sont regroupés sur la ligne sans nom de taxon.
- **Échantillon sans read** (barcode vide, tout filtré, tout hôte, aucun read 16S) : le run continue, l'échantillon apparaît avec 0 read classé.
- **Sous-échantillonnage** : EMU devient très lent au-delà de quelques dizaines de milliers de reads (la base 2026 est très redondante : ~30 reads/s avec 4 cœurs, plus de 12 h pour 1,4 million de reads). Au plus `--emu_max_reads` reads (20 000 par défaut) sont tirés au hasard par échantillon, avec une graine fixe : relancer le pipeline sur les mêmes données donne les mêmes reads (Chopper tourne sur 1 seul cœur pour conserver leur ordre). Avec 20 000 reads, un taxon à 1 % représente ~200 reads. Les nombres de reads d'EMU et du contrôle interne portent sur ces reads analysés ; `emu_reads_summary.tsv` donne, pour chaque échantillon, le nombre de reads avant et après sous-échantillonnage.
- **Limite de détection** : EMU retire les espèces de moins de 10 reads dans un échantillon de plus de 1 000 reads alignés (0,05 % pour 20 000 reads), de moins d'1 read en dessous. Ce seuil est fixé dans EMU : seul le nombre de reads analysés (`--emu_max_reads`) change le pourcentage détectable.
- **Seuils d'affichage** (≥ 200 reads et ≥ 1 %) : appliqués dans le rapport HTML et modifiables dans la page ; les tables ci-dessus contiennent tous les taxons gardés par EMU.

### Rapport HTML (`output/rapport_16S.html`)

Un seul fichier, au style du rapport phyloreport (logo HPSJ), à ouvrir dans un navigateur, même sans accès à Internet.

**Rubriques repliées à l'ouverture**, en haut de page (un clic les ouvre) :
- **Paramètres du run**, avec la limite de détection d'EMU et les seuils par défaut ;
- **Résumé par échantillon** : reads bruts, après Chopper, reads hôte (nombre et %), sans l'hôte, analysés et classés par EMU ;
- **Contrôle qualité (NanoStat)** avant / après Chopper : graphique des reads (échelle log ; « 0 read » est écrit en toutes lettres) et tableau (reads, Mb, longueur médiane, Q médian, N50) ;
- **Abondances relatives (EMU)** de tous les échantillons : barres empilées, une colonne par échantillon, avec la **part des reads analysés qui a pu être classée** au-dessus de chaque barre (les barres vont toujours jusqu'à 100 % des reads *classés*), et tableau détaillé. Les 8 taxons les plus abondants ont chacun leur couleur, les autres sont regroupés dans « Autres taxons » (détail au survol).

**Cadre de résultats** : on choisit l'échantillon dans la liste (ou en cliquant sur son nom dans une rubrique), et le cadre affiche :
- le parcours des reads, des reads bruts aux reads classés ;
- la qualité des reads avant et après Chopper ;
- le contrôle interne : reads estimés et abondance (% des reads classés) de chaque souche ;
- les abondances relatives, avec le nombre de reads sur lequel elles sont calculées.

Points communs aux deux vues des abondances :
- rang au choix : **espèce, genre ou famille** ;
- un taxon est affiché s'il atteint **à la fois** le nombre de reads minimum (200 par défaut) **et** l'abondance minimale (1 % par défaut) ; ces deux seuils se modifient dans la page, pour les deux vues en même temps ; le reste est regroupé dans « Sous les seuils » ;
- le contrôle interne est retiré et les abondances recalculées sur 100 % des reads classés ;
- export **CSV** de l'échantillon ou de tous (séparateur « ; », compatible Excel).

À l'impression, seuls l'échantillon affiché et les rubriques ouvertes sont imprimés.

## Tests

Un jeu de données synthétique (`tests/data/`, aucune donnée de patient) permet de vérifier qu'une modification ne casse rien :

```bash
nextflow run . -profile test     # pipeline complet sur 4 petits échantillons (~1 min)
tests/run_tests.sh               # plusieurs scénarios, résultats comparés à ceux attendus
python3 -m unittest discover -s tests   # tests unitaires des scripts de bin/ (nécessite pandas)
```

Ces tests sont lancés par GitHub Actions (`.github/workflows/tests.yml`) à chaque pull request, avec les images Docker figées et la version de Nextflow fournie par EPI2ME Desktop (23.04.2). Le contenu du jeu de test est décrit dans `tests/make_test_data.py`.

## Images Docker

Toutes les images sont figées sur une version exacte pour garantir la reproductibilité.

| Outil | Image |
|---|---|
| NanoStat | `quay.io/biocontainers/nanostat:1.6.0--pyhdfd78af_0` |
| Chopper | `quay.io/biocontainers/chopper:0.9.0--hdcf5f25_0` |
| minimap2 (hôte) | `staphb/minimap2:2.31` |
| pigz (compression finale) | `quay.io/biocontainers/pigz:2.8` |
| EMU | `quay.io/biocontainers/emu:3.6.2--hdfd78af_0` |
| Rapport (Python) | `python:3.12.16` (image officielle, figée par son empreinte sha256) |
