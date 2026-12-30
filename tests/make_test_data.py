#!/usr/bin/env python3
"""
make_test_data.py
-----------------
Fabrique le jeu de données synthétique de tests/data/ (profil Nextflow "test").

Ce script n'est PAS exécuté par le pipeline ni par les tests : le jeu produit
est versionné dans le dépôt, pour que tout le monde teste sur les mêmes reads.
Il est conservé pour qu'on puisse savoir exactement ce que contient ce jeu, et
le refaire à l'identique (graine fixe) à partir de la base EMU de mars 2026.

Aucune donnée de patient : les reads sont simulés à partir de séquences 16S
publiques de la base EMU, avec ~3 % d'erreurs (substitutions, insertions,
délétions), dans les deux sens de lecture.

Échantillons (tests/data/fastq/) :
    barcode01  500 reads : 4 bactéries, Spike-in Control II et 50 reads "hôte"
    barcode02  500 reads : 90 % de séquences aléatoires (non classables)
    barcode03  archive gzip valide mais vide (barcode sans reads)
    barcode04  100 reads trop courts : 0 read après Chopper (en-têtes au format
               "clé=valeur" de MinKNOW ; les autres sont au format Dorado)
Génome hôte (tests/data/host/) : 20 000 bases aléatoires, qui ne ressemblent à
aucune bactérie. Sert à tester le retrait de l'hôte sans télécharger GRCh38.
Fichiers corrompus (tests/data/fastq_corrompu/), qui doivent arrêter le run :
    illisible  ce n'est pas du gzip malgré l'extension .gz
    tronque    archive coupée au milieu (transfert interrompu)

Usage :
    make_test_data.py --emu-db /data/databases/emu_db/emu_db_mar2026 --output tests/data
"""

import argparse
import gzip
import os
import random

# Espèces gardées dans la base réduite (toutes les souches des contrôles Zymo
# doivent y être : le pipeline le vérifie au démarrage).
SPECIES = [
    "Staphylococcus aureus", "Escherichia coli", "Klebsiella pneumoniae",
    "Fusobacterium nucleatum", "Streptococcus pneumoniae",
    "Truepera radiovictrix", "Imtechella halotolerans", "Allobacillus halotolerans",
]
MAX_SEQS = 3  # séquences gardées par espèce

BARCODE01 = {
    "Staphylococcus aureus": 150, "Escherichia coli": 150, "Klebsiella pneumoniae": 50,
    "Fusobacterium nucleatum": 25, "Truepera radiovictrix": 25,
    "Imtechella halotolerans": 25, "Allobacillus halotolerans": 25,
}
HOST_READS = 50

# Origine fictive écrite dans les en-têtes
MODEL = "dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
RUN_ID = "00000000-1111-2222-3333-444444444444"
FLOW_CELL = "TEST00001"


def read_fasta(path):
    header, chunks = None, []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if header:
                    yield header, "".join(chunks)
                header, chunks = line[1:].rstrip("\n"), []
            else:
                chunks.append(line.strip().upper())
    if header:
        yield header, "".join(chunks)


def reverse_complement(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


def with_errors(rng, seq, rate=0.03):
    out = []
    for base in seq:
        if rng.random() >= rate:
            out.append(base)
            continue
        kind = rng.choice(["sub", "ins", "del"])
        if kind == "sub":
            out.append(rng.choice([b for b in "ACGT" if b != base]))
        elif kind == "ins":
            out.append(base + rng.choice("ACGT"))
    return "".join(out)


def fastq_record(rng, name, seq, index, old_header):
    # Une seule valeur de qualité par read (fichiers plus petits). 1 read sur
    # 20 est à Q7, sous le seuil Q10 : Chopper doit l'écarter.
    # L'en-tête porte les mêmes balises que ceux de Dorado (ou, pour un
    # échantillon, l'ancien format "clé=valeur" de MinKNOW) : elles sont relevées
    # par BASECALLING_INFO et doivent disparaître après Chopper. Identifiants fictifs.
    quality = 7 if rng.random() < 0.05 else rng.randint(14, 25)
    channel = rng.randint(1, 512)
    start = f"2026-01-15T{10 + index // 3600:02d}:{index // 60 % 60:02d}:{index % 60:02d}Z"
    if old_header:
        tags = (f" runid={RUN_ID} ch={channel} start_time={start} flow_cell_id={FLOW_CELL}"
                f" basecall_model_version_id={MODEL}")
    else:
        tags = (f"\tqs:f:{quality}\tch:i:{channel}\tst:Z:{start}\tf5:Z:{FLOW_CELL}_00000000_11111111_0.pod5"
                f"\tRG:Z:{RUN_ID}_{MODEL}_{name.split('_')[0]}")
    return f"@{name}{tags}\n{seq}\n+\n{chr(quality + 33) * len(seq)}\n"


def write_gz(path, text):
    # mtime=0 : le fichier produit est identique octet pour octet à chaque fois
    with open(path, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as out:
        out.write(text.encode("ascii"))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--emu-db", required=True, help="base EMU complète (emu_db_mar2026)")
    parser.add_argument("--output", required=True, help="dossier de sortie (tests/data)")
    args = parser.parse_args()
    rng = random.Random(42)

    db_dir = os.path.join(args.output, "emu_db")
    fastq_dir = os.path.join(args.output, "fastq")
    bad_dir = os.path.join(args.output, "fastq_corrompu")
    host_dir = os.path.join(args.output, "host")
    for folder in (db_dir, fastq_dir, bad_dir, host_dir):
        os.makedirs(folder, exist_ok=True)

    # ── Base EMU réduite ─────────────────────────────────────────────────────
    with open(os.path.join(args.emu_db, "taxonomy.tsv"), encoding="utf-8") as handle:
        header, *lines = handle.read().splitlines()
    kept = [line for line in lines if line.split("\t")[1] in SPECIES]
    species_of = {line.split("\t")[0]: line.split("\t")[1] for line in kept}
    with open(os.path.join(db_dir, "taxonomy.tsv"), "w", encoding="utf-8") as out:
        out.write("\n".join([header] + kept) + "\n")

    seqs = {name: [] for name in SPECIES}
    with open(os.path.join(db_dir, "species_taxid.fasta"), "w", encoding="utf-8") as out:
        for name, seq in read_fasta(os.path.join(args.emu_db, "species_taxid.fasta")):
            species = species_of.get(name.split(":")[0])
            if (species and len(seqs[species]) < MAX_SEQS
                    and 1300 <= len(seq) <= 1600 and set(seq) <= set("ACGT")):
                seqs[species].append(seq)
                # L'en-tête d'origine liste tous les génomes portant cette séquence
                # (jusqu'à 390 Ko) : EMU n'utilise que l'identifiant, on garde
                # en plus le premier génome pour savoir d'où vient la séquence.
                seq_id, _, genomes = name.partition(" ")
                out.write(f">{seq_id} {genomes.strip('[]').split(', ')[0]}\n{seq}\n")
    missing = [name for name in SPECIES if not seqs[name]]
    if missing:
        raise SystemExit(f"Espèces absentes de la base EMU : {', '.join(missing)}")

    # ── Génome hôte synthétique ──────────────────────────────────────────────
    host = "".join(rng.choices("ACGT", k=20000))
    with open(os.path.join(host_dir, "mini_hote.fa"), "w", encoding="ascii") as out:
        out.write(f">hote_test\n{host}\n")
    starts = [rng.randrange(len(host) - 1500) for _ in range(HOST_READS)]
    host_reads = [with_errors(rng, host[i:i + 1500]) for i in starts]

    # ── Échantillons ─────────────────────────────────────────────────────────
    def simulate(species, n):
        reads = []
        for _ in range(n):
            seq = with_errors(rng, rng.choice(seqs[species]))
            reads.append(seq if rng.random() < 0.5 else reverse_complement(seq))
        return reads

    def write_sample(name, reads, folder=fastq_dir):
        rng.shuffle(reads)
        text = "".join(fastq_record(rng, f"{name}_read{i}", seq, i, name == "barcode04")
                       for i, seq in enumerate(reads, 1))
        write_gz(os.path.join(folder, f"{name}.fastq.gz"), text)

    write_sample("barcode01", [r for sp, n in BARCODE01.items() for r in simulate(sp, n)] + host_reads)
    write_sample("barcode02", simulate("Streptococcus pneumoniae", 50)
                 + ["".join(rng.choices("ACGT", k=1500)) for _ in range(450)])
    write_sample("barcode03", [])
    write_sample("barcode04", [r[:400] for r in simulate("Escherichia coli", 100)])

    # ── Fichiers corrompus ───────────────────────────────────────────────────
    with open(os.path.join(bad_dir, "illisible.fastq.gz"), "w", encoding="ascii") as out:
        out.write("Ceci n'est pas une archive gzip.\n")
    write_sample("tronque", simulate("Escherichia coli", 50), bad_dir)
    path = os.path.join(bad_dir, "tronque.fastq.gz")
    with open(path, "rb") as handle:
        content = handle.read()
    with open(path, "wb") as out:
        out.write(content[: len(content) // 2])


if __name__ == "__main__":
    main()
