#!/usr/bin/env python3
"""
check_results.py
----------------
Compare les résultats d'un run sur le jeu de test (tests/data/) à ceux
attendus. S'arrête avec un message à la première différence.

Les nombres de reads après Chopper, après retrait de l'hôte et après tirage
doivent être EXACTS. Les reads estimés par EMU sont comparés à la composition
de barcode01 : à 1 read près quand tous les reads sont analysés (--all-reads),
à 30 reads près avec le tirage au hasard de 300 reads (écart d'échantillonnage).
Si une mise à jour volontaire d'un outil ou d'un réglage change ces valeurs,
elles sont à revoir ici, et le changement à signaler dans le message de commit.

Usage :
    check_results.py --results results --output output [--host --all-reads]
"""

import argparse
import csv
import os
import re
from datetime import datetime, timedelta

CHOPPER = {
    "barcode01": "Kept 477 reads out of 500 reads",
    "barcode02": "Kept 483 reads out of 500 reads",
    "barcode03": "Kept 0 reads out of 0 reads",       # archive vide
    "barcode04": "Kept 0 reads out of 100 reads",     # reads trop courts
}
HOST = {"barcode01": 50, "barcode02": 0, "barcode03": 0, "barcode04": 0}
MAX_READS = 300   # emu_max_reads du profil test

# Composition de barcode01 (reads classés par EMU quand tous sont analysés).
# "" = reads non classés : ce sont les 50 reads hôte, quand ils ne sont pas retirés.
BARCODE01 = {"Escherichia coli": 141, "Staphylococcus aureus": 145, "Klebsiella pneumoniae": 47,
             "Fusobacterium nucleatum": 23, "Truepera radiovictrix": 24,
             "Imtechella halotolerans": 23, "Allobacillus halotolerans": 24}


def read_tsv(path):
    with open(path, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check(label, found, expected):
    if found != expected:
        raise SystemExit(f"ÉCHEC : {label}\n  attendu : {expected}\n  obtenu  : {found}")
    print(f"  ok : {label}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--host", action="store_true", help="run lancé avec le mini-génome hôte")
    parser.add_argument("--all-reads", action="store_true", help="run lancé avec --emu_max_reads 0")
    args = parser.parse_args()

    def results(*parts):
        return os.path.join(args.results, *parts)

    found = {}
    for sample in CHOPPER:
        with open(results("chopper", f"{sample}_chopper.log"), encoding="utf-8") as handle:
            found[sample] = handle.read().strip()
    check("reads conservés par Chopper", found, CHOPPER)

    if args.host:
        rows = read_tsv(results("host", "host_summary.tsv"))
        check("reads hôte retirés", {r["sample"]: int(r["host_reads"]) for r in rows}, HOST)
        check("FASTQ sans l'hôte publiés", sorted(os.listdir(results("host_removed"))),
              [f"{sample}_nohost.fastq.gz" for sample in sorted(HOST)])

    kept = {sample: int(line.split()[1]) - (HOST[sample] if args.host else 0)
            for sample, line in CHOPPER.items()}
    analysed = kept if args.all_reads else {sample: min(n, MAX_READS) for sample, n in kept.items()}
    rows = read_tsv(results("emu", "emu_reads_summary.tsv"))
    check("reads analysés par EMU", {r["sample"]: int(r["reads_emu"]) for r in rows}, analysed)

    counts = {}
    for row in read_tsv(results("emu", "per_sample", "barcode01_rel-abundance.tsv")):
        counts[row["species"]] = counts.get(row["species"], 0.0) + float(row["estimated counts"])
    composition = dict(BARCODE01, **{"": 0 if args.host else HOST["barcode01"]})
    check("espèces trouvées dans barcode01", sorted(counts), sorted(composition))
    tolerance = 1 if args.all_reads else 30
    ratio = analysed["barcode01"] / kept["barcode01"]
    gaps = {sp: f"{counts[sp]:.1f} au lieu de {n * ratio:.1f}" for sp, n in composition.items()
            if abs(counts[sp] - n * ratio) > tolerance}
    check(f"reads par espèce dans barcode01 (à {tolerance} près)", gaps, {})

    rows = read_tsv(results("emu", "per_sample", "barcode02_rel-abundance.tsv"))
    unclassified = sum(float(r["estimated counts"]) for r in rows if not r["species"])
    check("environ 90 % de reads non classés dans barcode02", 0.85 < unclassified / analysed["barcode02"] < 0.95, True)

    # Outils attendus dans versions.yml, chacun avec un numéro de version
    tools = {"Chopper", "EMU", "NanoStat", "Nextflow"} | ({"minimap2 (hôte)", "pigz"} if args.host else set())
    with open(results("versions.yml"), encoding="utf-8") as handle:
        versions = dict(line.strip().split(": ") for line in handle)
    check("versions des outils", {tool for tool, v in versions.items() if v.strip('"')[:1].isdigit()}, tools)

    path = os.path.join(args.output, "rapport_16S.html")
    check("rapport_16S.html produit", os.path.getsize(path) > 10000, True)
    with open(path, encoding="utf-8") as handle:
        shown = re.search(r"Rapport généré le ([^<]*)<", handle.read()).group(1)
    gap = datetime.fromtimestamp(os.path.getmtime(path)) - datetime.strptime(shown, "%d/%m/%Y à %H:%M")
    check("rapport daté à l'heure locale", abs(gap) < timedelta(minutes=5), True)


if __name__ == "__main__":
    main()
