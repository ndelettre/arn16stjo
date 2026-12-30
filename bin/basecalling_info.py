#!/usr/bin/env python3
"""
basecalling_info.py
-------------------
Relève, dans les en-têtes d'un FASTQ brut, d'où viennent les reads : modèle de
basecalling, run et flow cell, nombre de canaux, dates du premier et du dernier
read. Le pipeline réduit ensuite les en-têtes à l'identifiant du read (gain de
place) : ce tableau garde la trace de ce qui est retiré.

Deux formats d'en-tête sont reconnus :
  - Dorado récent, balises séparées par des tabulations :
      @id  ch:i:60  st:Z:2026-06-03T20:00:35Z  f5:Z:FBF11032_45872f2d_5161c240_5.pod5
           RG:Z:{run_id}_dna_r10.4.1_e8.2_400bps_sup@v5.2.0_barcode24
  - MinKNOW, "clé=valeur" séparés par des espaces :
      @id runid=... ch=60 start_time=... flow_cell_id=... basecall_model_version_id=...

Tous les reads sont lus, pas seulement le premier : si un FASTQ réunit plusieurs
runs ou plusieurs modèles, chacun a sa ligne. Une information absente des
en-têtes est laissée vide, jamais devinée.

Écrit un TSV : sample | basecall_model | flow_cell | run_id | reads | channels |
               first_read | last_read
(un échantillon sans read a une seule ligne, avec 0 read)

N'utilise que la bibliothèque standard de Python.

Usage :
    basecalling_info.py --input s.fastq.gz --sample s --output s_basecalling.tsv
"""

import argparse
import gzip
import re
import sys
import zlib

# Modèle Dorado, ex. dna_r10.4.1_e8.2_400bps_sup@v5.2.0
MODEL = rb"(?:dna|rna)[^\s_]*_[^\s@]+@v[0-9.]+"

RG_TAG = re.compile(rb"\tRG:Z:([^\t\n]*?)_(" + MODEL + rb")")
POD5_TAG = re.compile(rb"\tf5:Z:([^_\t\n]+)_")
CHANNEL_TAG = re.compile(rb"\tch:i:(\d+)")
START_TAG = re.compile(rb"\tst:Z:([^\t\n]+)")

RUN_KEY = re.compile(rb"\srunid=(\S+)")
MODEL_KEY = re.compile(rb"\s(?:basecall_)?model_version_id=(\S+)")
FLOW_CELL_KEY = re.compile(rb"\sflow_cell_id=(\S+)")
CHANNEL_KEY = re.compile(rb"\sch=(\d+)")
START_KEY = re.compile(rb"\sstart_time=(\S+)")

COLUMNS = ["sample", "basecall_model", "flow_cell", "run_id", "reads", "channels", "first_read", "last_read"]


def first_group(pattern, header):
    match = pattern.search(header)
    return match.group(1).decode() if match else ""


def parse_header(header):
    """Renvoie (modèle, flow cell, run, canal, date) ; '' si absent."""
    if b"\t" in header:
        read_group = RG_TAG.search(header)
        run_id, model = (g.decode() for g in read_group.groups()) if read_group else ("", "")
        return (model, first_group(POD5_TAG, header), run_id,
                first_group(CHANNEL_TAG, header), first_group(START_TAG, header))
    return (first_group(MODEL_KEY, header), first_group(FLOW_CELL_KEY, header), first_group(RUN_KEY, header),
            first_group(CHANNEL_KEY, header), first_group(START_KEY, header))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", required=True, help="FASTQ brut (.fastq ou .fastq.gz)")
    parser.add_argument("--sample", required=True, help="nom de l'échantillon")
    parser.add_argument("--output", required=True, help="fichier TSV de sortie")
    args = parser.parse_args()

    origins = {}   # (modèle, flow cell, run) → [reads, canaux, première date, dernière date]
    opener = gzip.open if args.input.endswith(".gz") else open
    try:
        with opener(args.input, "rb") as handle:
            for index, line in enumerate(handle):
                if index % 4:
                    continue
                model, flow_cell, run_id, channel, start = parse_header(line)
                entry = origins.setdefault((model, flow_cell, run_id), [0, set(), "", ""])
                entry[0] += 1
                if channel:
                    entry[1].add(channel)
                if start:
                    # Dates ISO 8601 : l'ordre alphabétique est l'ordre du temps
                    entry[2] = min(entry[2] or start, start)
                    entry[3] = max(entry[3], start)
    except (OSError, EOFError, zlib.error) as error:
        sys.exit(f"ERREUR : {args.input} n'est pas une archive gzip valide (transfert incomplet ?) : {error}")

    if not origins:
        origins[("", "", "")] = [0, set(), "", ""]
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for (model, flow_cell, run_id), (reads, channels, first, last) in sorted(
                origins.items(), key=lambda item: -item[1][0]):
            out.write("\t".join([args.sample, model, flow_cell, run_id, str(reads),
                                 str(len(channels)) if channels else "", first, last]) + "\n")


if __name__ == "__main__":
    main()
