#!/usr/bin/env python3
"""
report.py
---------
Génère le rapport HTML unique du pipeline ARN16StJo (style phyloreport) :

  - En-tête (logo HPSJ, date, version)
  - Quatre rubriques repliées à l'ouverture : paramètres du run et vues
    d'ensemble (résumé, contrôle qualité NanoStat, abondances EMU de tous les
    échantillons)
  - Un cadre de résultats où l'on choisit l'échantillon à afficher : parcours
    des reads, qualité avant / après Chopper, contrôle interne (reads et
    abondance par souche), abondances relatives
  Les abondances sont données par espèce / genre / famille, avec des seuils
  (reads minimum ET abondance minimale) modifiables dans la page et un export
  CSV. Le contrôle interne est retiré et les abondances recalculées sur 100 %.

Le script n'utilise que la bibliothèque standard de Python (3.7+). La page ne
charge rien depuis Internet : graphiques en HTML/CSS, dessinés par le script
qu'elle contient à partir des données écrites ici.

Fichiers lus dans --input-dir :
    {sample}_raw_nanostat.tsv, {sample}_filtered_nanostat.tsv   (NanoStat --tsv)
    {sample}_host.tsv                                           (HOST_FILTER, optionnel)
    {sample}_subsample.tsv                                      (SUBSAMPLE)
    {sample}_rel-abundance.tsv                                  (EMU)
    spike_in_counts.tsv                                         (SPIKE_IN, si contrôle interne)
Avec --versions : versions.yml                                  (versions des outils)

Usage :
    report.py --input-dir . --output rapport_16S.html --logo logo.webp \
        --version 0.3.0 --spike-name "Spike-in Control II (D6321)" \
        --spike-species "Truepera radiovictrix,Imtechella halotolerans,..." \
        --param "Base EMU=/data/databases/emu_db/emu_db_mar2026" --versions versions.yml
"""

import argparse
import base64
import csv
import glob
import html
import json
import os
import re
from datetime import datetime

NOT_CLASSIFIED = {"unmapped", "mapped_filtered", "mapped_unclassified"}
RANKS = [("species", "Espèce"), ("genus", "Genre"), ("family", "Famille")]


# ─────────────────────────────────────────────────────────────────────────────
# Lecture des fichiers
# ─────────────────────────────────────────────────────────────────────────────
def natural_key(text):
    """Tri naturel : barcode2 avant barcode10."""
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def files_by_sample(input_dir, suffix):
    found = {}
    for path in glob.glob(os.path.join(input_dir, "*" + suffix)):
        found[os.path.basename(path)[: -len(suffix)]] = path
    return found


def read_nanostat(path):
    """NanoStat --tsv : lignes 'métrique<TAB>valeur'."""
    stats = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] != "Metrics":
                stats[parts[0]] = parts[1]

    def num(key):
        try:
            return float(stats.get(key, 0))
        except ValueError:
            return 0.0

    return {
        "reads": int(num("number_of_reads")),
        "bases": num("number_of_bases"),
        "median_length": num("median_read_length"),
        "median_qual": num("median_qual"),
        "n50": num("n50"),
    }


def read_single_row_tsv(path):
    rows = read_rows_tsv(path)
    return rows[0] if rows else {}


def read_rows_tsv(path):
    with open(path, encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_versions(path):
    """versions.yml écrit par le pipeline : une ligne 'Outil: "version"' par outil."""
    with open(path, encoding="utf-8") as handle:
        pairs = [line.strip().partition(": ") for line in handle if line.strip()]
    return [(tool, version.strip('"')) for tool, _, version in pairs]


def read_emu(path, spike_species):
    """
    Table EMU {sample}_rel-abundance.tsv (avec "estimated counts").
    Renvoie les reads estimés par taxon (hors contrôle interne) pour chaque
    rang, et les totaux utiles au résumé. Le contrôle interne est seulement
    écarté ici : ses reads et abondances sont calculés par spike_in_counts.py.
    """
    by_rank = {rank: {} for rank, _ in RANKS}
    total = classified = bacteria = 0.0
    with open(path, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            try:
                reads = float(row.get("estimated counts") or 0)
            except ValueError:
                reads = 0.0
            total += reads
            if row.get("tax_id") in NOT_CLASSIFIED:
                continue
            classified += reads
            species = (row.get("species") or "").strip()
            if species in spike_species:
                continue
            bacteria += reads
            for rank, label in RANKS:
                name = (row.get(rank) or "").strip() or "Non attribué ({})".format(label.lower())
                by_rank[rank][name] = by_rank[rank].get(name, 0.0) + reads
    return {
        "by_rank": by_rank,
        "total": total,
        "classified": classified,
        "bacteria": bacteria,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Mise en forme
# ─────────────────────────────────────────────────────────────────────────────
def fmt_int(value):
    return "{:,}".format(int(round(value))).replace(",", " ")


def esc(text):
    return html.escape(str(text))


def detection_limit(max_reads):
    """Plus petit nombre de reads avec lequel EMU garde une espèce.

    Seuil adaptatif écrit dans le code d'EMU 3.6.2 (freq_thresh), sans option pour
    le modifier : abondance ≥ 10 / n au-delà de 1 000 reads alignés sur la base, soit 10 reads ;
    ≥ 1 / (n + 1) sinon, soit 1 read. À relire si la version d'EMU change.
    """
    if 0 < max_reads <= 1000:
        return "1 read par espèce"
    share = " (soit {} % pour {} reads)".format(
        "{:.2g}".format(1000 / max_reads).replace(".", ","), fmt_int(max_reads)) if max_reads else ""
    return "10 reads par espèce{} ; 1 read si l'échantillon a au plus {} reads".format(share, fmt_int(1000))


# ─────────────────────────────────────────────────────────────────────────────
# Rapport
# ─────────────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", default=".")
    parser.add_argument("--output", required=True)
    parser.add_argument("--logo", help="logo (WEBP) affiché dans l'en-tête")
    parser.add_argument("--version", default="")
    parser.add_argument("--utc-offset", type=lambda text: datetime.strptime(text, "%z").tzinfo,
                        help="décalage de l'heure locale (ex. +01:00) ; sans cette option, heure du système")
    parser.add_argument("--title", default="Rapport d'analyse 16S full-length")
    parser.add_argument("--spike-name", default="")
    parser.add_argument("--spike-species", default="", help="espèces du contrôle, séparées par des virgules")
    parser.add_argument("--max-reads", type=int, default=0, help="--emu_max_reads utilisé")
    parser.add_argument("--min-reads", type=float, default=200, help="seuil d'affichage par défaut (reads)")
    parser.add_argument("--min-pct", type=float, default=1, help="seuil d'affichage par défaut (%%)")
    parser.add_argument("--param", action="append", default=[], help="'Nom=valeur' affiché dans les paramètres")
    parser.add_argument("--versions", help="versions.yml (lignes 'Outil: \"version\"') affiché en pied de page")
    args = parser.parse_args()

    spike_species = [s.strip() for s in args.spike_species.split(",") if s.strip()]

    raw = {s: read_nanostat(p) for s, p in files_by_sample(args.input_dir, "_raw_nanostat.tsv").items()}
    filt = {s: read_nanostat(p) for s, p in files_by_sample(args.input_dir, "_filtered_nanostat.tsv").items()}
    host = {s: read_single_row_tsv(p) for s, p in files_by_sample(args.input_dir, "_host.tsv").items()}
    sub = {s: read_single_row_tsv(p) for s, p in files_by_sample(args.input_dir, "_subsample.tsv").items()}
    emu = {s: read_emu(p, spike_species) for s, p in files_by_sample(args.input_dir, "_rel-abundance.tsv").items()}

    samples = sorted(set(raw) | set(filt) | set(emu), key=natural_key)

    # ── Chiffres par échantillon ─────────────────────────────────────────────
    # None (« — » dans la page) = non mesuré, à ne pas confondre avec 0.
    # Contrôle interne : chiffres repris tels quels de spike_in_counts.tsv
    # (process SPIKE_IN) : un seul calcul, donc les mêmes valeurs dans le
    # tableau publié et dans le rapport.
    spike_counts = {}
    if spike_species:
        spike_counts = {(row["sample"], row["species"]): row
                        for row in read_rows_tsv(os.path.join(args.input_dir, "spike_in_counts.tsv"))}

    def spike_row(sample, species):
        count = spike_counts.get((sample, species))
        # Sans aucun read classé, un pourcentage n'a pas de sens
        has_classified = sample in emu and emu[sample]["classified"] > 0
        return {"name": species,
                "reads": float(count["estimated_reads"]) if count else None,
                "pct": float(count["pct_classified"]) if count and has_classified else None}

    def quality(stats):
        if stats is None:
            return dict.fromkeys(("reads", "mb", "len", "q", "n50"))
        return {"reads": stats["reads"], "mb": stats["bases"] / 1e6, "len": stats["median_length"],
                "q": stats["median_qual"], "n50": stats["n50"]}

    run_data = {
        "spikeName": args.spike_name,
        "summaryNote": ("EMU analyse au plus {} reads par échantillon, tirés au hasard (graine fixe). Les abondances "
                        "et le contrôle interne portent sur ces reads.").format(fmt_int(args.max_reads))
                       if args.max_reads else "",
        "samples": {s: {
            "raw": quality(raw.get(s)),
            "filt": quality(filt.get(s)),
            "host": int(host[s]["host_reads"]) if s in host else None,
            "nohost": int(sub[s]["reads_nohost"]) if s in sub else None,
            "analysed": int(sub[s]["reads_emu"]) if s in sub else None,
            "spike": [spike_row(s, species) for species in spike_species],
        } for s in samples},
    }

    # ── Données des abondances pour le graphique interactif ─────────────────
    # "analysed" = tous les reads analysés par EMU, classés ou non : sert
    # seulement à montrer la part non classée, pas à calculer les abondances.
    abundance = {"samples": samples, "analysed": {}, "totals": {}, "classified": {}, "ranks": {}, "order": {},
                 "minReads": args.min_reads, "minPct": args.min_pct}
    for s in samples:
        abundance["analysed"][s] = round(emu[s]["total"], 3) if s in emu else 0
        abundance["totals"][s] = round(emu[s]["bacteria"], 3) if s in emu else 0
        abundance["classified"][s] = round(emu[s]["classified"], 3) if s in emu else 0
    for rank, _ in RANKS:
        taxa = {}
        for s in samples:
            if s not in emu:
                continue
            for name, reads in emu[s]["by_rank"][rank].items():
                taxa.setdefault(name, {})[s] = round(reads, 3)
        # Ordre fixe des couleurs : taxons classés par leur abondance maximale
        # dans un échantillon (un pathogène dominant d'un seul échantillon
        # garde sa couleur), puis par abondance cumulée.
        def share(name):
            values = [reads / abundance["totals"][s] for s, reads in taxa[name].items()
                      if abundance["totals"][s] > 0]
            return (max(values) if values else 0, sum(values))
        abundance["ranks"][rank] = taxa
        abundance["order"][rank] = sorted(taxa, key=share, reverse=True)

    # ── Paramètres et pied de page ───────────────────────────────────────────
    params_rows = []
    for item in args.param:
        key, _, value = item.partition("=")
        params_rows.append("<tr><th>{}</th><td>{}</td></tr>".format(esc(key), esc(value)))
    params_rows.append("<tr><th>Limite de détection EMU</th><td>{}</td></tr>".format(
        detection_limit(args.max_reads)))
    # Seuils par défaut du run : ceux d'une vue modifiée sont écrits sous
    # le tableau d'abondance de l'échantillon (fonction renderAbundance() du gabarit).
    params_rows.append("<tr><th>Seuils d'affichage par défaut</th><td>≥ {} reads et ≥ {} %</td></tr>".format(
        "{:g}".format(args.min_reads).replace(".", ","), "{:g}".format(args.min_pct).replace(".", ",")))
    tools = ", ".join("{} {}".format(k, v) for k, v in (read_versions(args.versions) if args.versions else []))

    logo_html = ""
    if args.logo and os.path.exists(args.logo):
        with open(args.logo, "rb") as handle:
            logo_b64 = base64.b64encode(handle.read()).decode("ascii")
        logo_html = ('<div class="logo"><img src="data:image/webp;base64,{}" '
                     'alt="Hôpitaux Paris Saint-Joseph Marie-Lannelongue"></div><div class="divider"></div>'
                     ).format(logo_b64)

    total_raw = sum(raw[s]["reads"] for s in raw)
    now = datetime.now(args.utc_offset)

    def js_json(obj):
        return json.dumps(obj, ensure_ascii=False).replace("</", "<\\/")

    replacements = {
        "%%TITLE%%": esc(args.title),
        "%%LOGO%%": logo_html,
        "%%SUBTITLE%%": "{} échantillon{}, {} reads bruts".format(
            len(samples), "s" if len(samples) > 1 else "", fmt_int(total_raw)),
        "%%DATE%%": now.strftime("%d/%m/%Y"),
        "%%VERSION%%": esc("ARN16StJo v" + args.version if args.version else "ARN16StJo"),
        "%%PARAMS%%": "".join(params_rows),
        "%%TOOLS%%": esc(tools),
        "%%GENERATED%%": now.strftime("%d/%m/%Y à %H:%M"),
        "%%RUN_DATA%%": js_json(run_data),
        "%%ABUNDANCE_DATA%%": js_json(abundance),
    }
    page = TEMPLATE
    for key, value in replacements.items():
        page = page.replace(key, value)
    with open(args.output, "w", encoding="utf-8") as out:
        out.write(page)


# ─────────────────────────────────────────────────────────────────────────────
# Gabarit HTML (style phyloreport). Les graphiques et les seuils sont gérés
# en JavaScript : les seuils se modifient directement dans la page.
# ─────────────────────────────────────────────────────────────────────────────
TEMPLATE = r"""<!DOCTYPE html>
<html lang="fr">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>%%TITLE%%</title>
<style>
    * { box-sizing: border-box; margin: 0; padding: 0; }
    body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; background: #f5f6fa; color: #2c3e50; font-size: 14px; }
    header { background: white; border-bottom: 1px solid #e8eaf0; padding: 1.25rem 2.5rem; display: flex; align-items: center; justify-content: space-between; gap: 1rem; flex-wrap: wrap; }
    .header-left { display: flex; align-items: center; gap: 1.5rem; }
    .logo img { height: 56px; width: auto; display: block; }
    .divider { width: 1px; height: 52px; background: #e8eaf0; }
    h1 { font-size: 18px; font-weight: 600; color: #1a252f; }
    .header-left p { font-size: 13px; color: #66727f; margin-top: 3px; }
    .header-right { text-align: right; }
    .header-right .date { font-weight: 500; }
    .header-right .version { font-size: 12px; color: #66727f; margin-top: 2px; }
    .container { max-width: 1280px; margin: 0 auto; padding: 1.5rem 2.5rem 2rem; }

    .folds { background: white; border: 1px solid #e8eaf0; border-radius: 12px; margin-bottom: 1.25rem; }
    .folds > details + details { border-top: 1px solid #e8eaf0; }
    .folds > details > summary { padding: 0.6rem 1.5rem; cursor: pointer; font-weight: 600; color: #52606d; border-radius: 12px; }
    .folds > details > summary:hover { color: #1a252f; }
    .fold { padding: 0.5rem 1.5rem 1.5rem; }
    .kv { width: auto; }
    .kv th { border: none; padding: 4px 24px 4px 0; vertical-align: top; white-space: nowrap; }
    .kv td { padding: 4px 0; border: none; overflow-wrap: anywhere; }
    .scroll { overflow-x: auto; }
    .scroll th { white-space: nowrap; }
    .scroll th.num, .scroll td.num { padding-left: 18px; }
    th.grp { text-align: center; border-left: 12px solid white; padding-right: 0; }
    .link { font: inherit; color: #2471a3; background: none; border: none; padding: 0; cursor: pointer; text-align: left; overflow-wrap: anywhere; }
    .link:hover { text-decoration: underline; }
    .legend { display: flex; flex-wrap: wrap; gap: 6px 18px; margin-bottom: 0.75rem; font-size: 13px; }
    .swatch { display: inline-block; width: 11px; height: 11px; border-radius: 3px; margin-right: 6px; vertical-align: -1px; }
    /* Graphiques à barres verticales : axe à gauche, une colonne par échantillon.
       --n = nombre d'échantillons, --foot = hauteur des noms inclinés */
    .vplot { --left: max(62px, var(--foot)); min-width: calc(var(--n) * 34px + var(--left)); padding-left: var(--left); margin-bottom: 1rem; }
    .vplot .unit { color: #66727f; font-size: 12px; margin: 0 0 12px calc(-1 * var(--left)); }
    .vrow { display: grid; grid-template-columns: repeat(var(--n), minmax(0, 1fr)); position: relative; }
    .varea { height: 340px; border-bottom: 1px solid #aab2bd; }
    .tick { position: absolute; left: 0; right: 0; border-top: 1px solid #e3e6eb; }
    .tick span { position: absolute; right: calc(100% + 8px); top: -8px; font-size: 11px; color: #66727f; white-space: nowrap; }
    .tick.base { border: none; }
    .vcol { position: relative; height: 340px; display: flex; justify-content: center; align-items: flex-end; gap: 1px; }
    .vcol .one { width: 34%; max-width: 18px; border-radius: 3px 3px 0 0; }
    .vcol .word { writing-mode: vertical-rl; transform: rotate(180deg); font-size: 11px; color: #52606d; padding-top: 4px; white-space: nowrap; }
    .segs { width: 70%; max-width: 44px; height: 100%; display: flex; flex-direction: column-reverse; gap: 2px; }
    .segs div { min-height: 1px; }
    .segs div:last-child { border-radius: 3px 3px 0 0; }
    .segs div:hover, .vcol .one:hover { filter: brightness(0.88); }
    .vtop { font-size: 11px; font-variant-numeric: tabular-nums; min-height: 28px; align-items: end; margin-bottom: 12px; text-align: center; }
    .vtop .rowname { position: absolute; right: calc(100% + 8px); bottom: 0; line-height: 1.2; color: #66727f; text-align: right; white-space: nowrap; }
    .vfoot { height: var(--foot); }
    .vfoot > div { position: relative; }
    .vfoot .link { position: absolute; right: 50%; top: 6px; font-size: 12px; white-space: nowrap; transform: rotate(-45deg); transform-origin: top right; }
    .inner > summary { cursor: pointer; color: #2471a3; margin-bottom: 0.5rem; }
    .first td { border-top: 1px solid #dfe3e9; }
    #tip { position: fixed; z-index: 9; pointer-events: none; background: #1a252f; color: white; font-size: 12px; line-height: 1.45; padding: 6px 10px; border-radius: 6px; max-width: 320px; display: none; white-space: pre-line; }

    .result { background: white; border: 1px solid #e8eaf0; border-radius: 12px; display: grid; grid-template-columns: 232px minmax(0, 1fr); min-height: 758px; }
    .picker { border-right: 1px solid #e8eaf0; background: #fafbfc; border-radius: 12px 0 0 12px; position: relative; min-height: 420px; }
    .picker-in { position: absolute; inset: 0; display: flex; flex-direction: column; padding: 1rem 0 0.5rem; }
    .picker label { display: block; padding: 0 1rem 6px; font-weight: 600; color: #52606d; font-size: 13px; }
    .picker input { margin: 0 1rem 8px; font: inherit; font-size: 13px; padding: 6px 10px; border: 1px solid #d5d8de; border-radius: 6px; background: white; color: inherit; min-width: 0; }
    .picker ul { list-style: none; overflow-y: auto; flex: 1; padding: 2px 8px; }
    .picker button { width: 100%; font: inherit; font-size: 13px; text-align: left; border: none; background: none; color: inherit; padding: 6px 8px; border-radius: 6px; cursor: pointer; display: flex; justify-content: space-between; gap: 8px; }
    .picker button span { color: #66727f; font-variant-numeric: tabular-nums; }
    .picker button:hover { background: #eceff4; }
    .picker button[aria-current="true"] { background: #2471a3; color: white; font-weight: 600; }
    .picker button[aria-current="true"] span { color: white; font-weight: 400; }
    .picker .none { padding: 6px 8px; color: #66727f; font-size: 13px; }
    .mobile-select { display: none; }
    :focus-visible { outline: 2px solid #2471a3; outline-offset: 2px; }

    .panel { padding: 1.25rem 1.75rem 1.75rem; min-width: 0; }
    .panel-head { display: flex; align-items: center; justify-content: space-between; gap: 1rem; flex-wrap: wrap; margin-bottom: 1.25rem; }
    .panel-head h2 { font-size: 22px; font-weight: 700; color: #1a252f; overflow-wrap: anywhere; }
    .panel-head .nav { display: flex; align-items: center; gap: 8px; color: #66727f; font-size: 13px; }
    .btn { font: inherit; font-size: 13px; padding: 6px 12px; border-radius: 6px; border: 1px solid #d5d8de; background: white; color: #2c3e50; cursor: pointer; }
    .btn:hover { background: #f5f6fa; }
    .btn:disabled { opacity: 0.45; cursor: default; }

    h3 { font-size: 15px; font-weight: 600; color: #1a252f; margin-bottom: 0.75rem; }
    .block { margin-bottom: 1.75rem; }
    .block:last-child { margin-bottom: 0; }
    .steps { display: grid; grid-template-columns: repeat(5, minmax(0, 1fr)); border: 1px solid #e8eaf0; border-radius: 8px; margin-bottom: 1.75rem; }
    .steps div { padding: 10px 14px; border-left: 1px solid #e8eaf0; }
    .steps div:first-child { border-left: none; }
    .steps dt { font-size: 12px; color: #66727f; }
    .steps dd { font-size: 19px; font-weight: 600; font-variant-numeric: tabular-nums; margin-top: 2px; white-space: nowrap; }
    .steps dd + dd { font-size: 12px; font-weight: 400; color: #66727f; }
    .pair { display: grid; grid-template-columns: repeat(2, minmax(0, 1fr)); gap: 2rem; }
    table { width: 100%; border-collapse: collapse; font-size: 13px; }
    th { text-align: left; font-weight: 500; color: #66727f; padding: 6px 10px 6px 0; border-bottom: 1px solid #dfe3e9; }
    td { padding: 7px 10px 7px 0; border-bottom: 1px solid #f0f2f5; }
    tr:last-child td { border-bottom: none; }
    th.num, td.num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; padding-right: 0; padding-left: 10px; }
    i { font-style: italic; }
    .note { font-size: 12px; color: #66727f; margin-top: 0.6rem; line-height: 1.5; }
    .zero { color: #66727f; }

    .controls { display: flex; flex-wrap: wrap; align-items: flex-end; gap: 12px; margin-bottom: 1rem; }
    .controls label { display: block; font-size: 12px; color: #66727f; }
    .controls select, .controls input { display: block; margin-top: 4px; font: inherit; font-size: 13px; color: #2c3e50; padding: 6px 10px; border: 1px solid #d5d8de; border-radius: 6px; background: white; height: 32px; }
    .controls input { width: 100px; }
    .controls .push { margin-left: auto; display: flex; gap: 8px; }
    .bars td.taxon { width: 30%; overflow-wrap: anywhere; }
    .bars td.bar { width: 46%; padding-right: 0; }
    .track { height: 16px; background: #f0f2f5; border-radius: 0 4px 4px 0; }
    .fill { height: 100%; background: #2a78d6; border-radius: 0 4px 4px 0; min-width: 2px; }
    .rest .fill { background: #a9afb8; }
    .rest td { color: #52606d; }
    .empty { padding: 1.25rem; border: 1px solid #e8eaf0; border-radius: 8px; color: #52606d; }

    footer { background: white; border-top: 1px solid #e8eaf0; padding: 1rem 2.5rem; display: flex; flex-wrap: wrap; align-items: center; gap: 6px 14px; font-size: 12px; color: #66727f; }
    footer .gen { margin-left: auto; }

    @media screen and (max-width: 860px) {
        header, .container, footer { padding-left: 16px; padding-right: 16px; }
        .result { grid-template-columns: minmax(0, 1fr); min-height: 0; }
        .picker { display: none; }
        .mobile-select { display: block; width: 100%; font: inherit; padding: 8px 10px; border: 1px solid #d5d8de; border-radius: 6px; background: white; color: inherit; margin-bottom: 1rem; }
        .panel { padding: 1rem; }
        .pair { grid-template-columns: minmax(0, 1fr); gap: 1.75rem; }
        .steps { grid-template-columns: repeat(2, minmax(0, 1fr)); }
        .steps div { border-left: none; }
        .bars td.taxon { width: 42%; }
        .bars td.bar { width: 18%; }
        .controls .push { margin-left: 0; }
        .fold { padding: 0.5rem 1rem 1rem; }
        .folds > details > summary { padding: 0.6rem 1rem; }
        .kv th { white-space: normal; }
    }
    @media print {
        body { background: white; }
        .picker, .nav, .mobile-select, .controls .push, .controls .btn { display: none !important; }
        .result { display: block; border: none; min-height: 0; }
        .panel { padding: 0; }
        .container { padding-top: 1rem; }
        .vplot { min-width: 0; }
        .vtop { font-size: 9px; }
        .scroll { overflow: visible; }
        .scroll table { font-size: 10px; }
        .scroll th.num, .scroll td.num { padding-left: 8px; }
        .block { margin-bottom: 1.25rem; }
        .folds > details:not([open]) { display: none; }
        .folds:not(:has(> details[open])) { display: none; }
        .fill, .track, .segs div, .swatch, .one, .tick { print-color-adjust: exact; -webkit-print-color-adjust: exact; }
        .block, tr { break-inside: avoid; }
    }
</style>
</head>
<body>
<header>
    <div class="header-left">
        %%LOGO%%
        <div><h1>%%TITLE%%</h1><p>%%SUBTITLE%%</p></div>
    </div>
    <div class="header-right"><div class="date">%%DATE%%</div><div class="version">%%VERSION%%</div></div>
</header>

<div class="container">
    <div class="folds">
        <details><summary>Paramètres du run</summary><div class="fold"><table class="kv">%%PARAMS%%</table></div></details>
        <details><summary>Résumé par échantillon</summary><div class="fold"><div class="scroll" id="all_summary"></div></div></details>
        <details><summary>Contrôle qualité des reads (NanoStat)</summary><div class="fold"><div id="all_qc"></div></div></details>
        <details><summary>Abondances relatives (EMU)</summary><div class="fold">
                <div class="controls">
                    <div><label>Rang<select data-k="rank"><option value="species">Espèce</option><option value="genus">Genre</option><option value="family">Famille</option></select></label></div>
                    <div><label>Reads minimum<input data-k="minReads" type="number" min="0" step="1"></label></div>
                    <div><label>Abondance min. (%)<input data-k="minPct" type="number" min="0" max="100" step="0.1"></label></div>
                    <button class="btn reset" type="button">Seuils par défaut</button>
                    <div class="push"><button class="btn" id="csvAll" type="button">CSV de tous les échantillons</button></div>
                </div>
                <div id="all_ab"></div>
                <details class="inner"><summary>Tableau détaillé</summary><div class="scroll" id="all_table"></div></details>
        </div></details>
    </div>

    <div class="result">
        <nav class="picker" aria-label="Échantillons"><div class="picker-in">
            <label for="filter">Échantillons <span style="font-weight:400;color:#66727f">(reads analysés)</span></label>
            <input id="filter" type="search" placeholder="Rechercher" autocomplete="off">
            <ul id="list"></ul>
        </div></nav>
        <main class="panel">
            <select class="mobile-select" id="mobile" aria-label="Échantillon à afficher"></select>
            <div class="panel-head">
                <h2 id="name" aria-live="polite"></h2>
                <div class="nav"><button class="btn" id="prev" type="button">Précédent</button><span id="pos"></span><button class="btn" id="next" type="button">Suivant</button></div>
            </div>

            <dl class="steps" id="steps"></dl>

            <div class="pair block">
                <section><h3>Qualité des reads</h3><div id="qc"></div></section>
                <section><h3>Contrôle interne</h3><div id="spike"></div></section>
            </div>

            <section class="block">
                <h3>Abondances relatives</h3>
                <div class="controls">
                    <div><label>Rang<select data-k="rank"><option value="species">Espèce</option><option value="genus">Genre</option><option value="family">Famille</option></select></label></div>
                    <div><label>Reads minimum<input data-k="minReads" type="number" min="0" step="1"></label></div>
                    <div><label>Abondance min. (%)<input data-k="minPct" type="number" min="0" max="100" step="0.1"></label></div>
                    <button class="btn reset" type="button">Seuils par défaut</button>
                    <div class="push"><button class="btn" id="csvOne" type="button">CSV de l'échantillon</button></div>
                </div>
                <div id="abundance"></div>
                <p class="note" id="abnote"></p>
            </section>
        </main>
    </div>
</div>

<div id="tip" role="tooltip"></div>

<footer><span>%%TOOLS%%</span><span class="gen">Rapport généré le %%GENERATED%%</span></footer>

<script>
// Données écrites par report.py. RUN : chiffres par échantillon (null = non mesuré)
// AB : reads estimés par taxon, contrôle interne exclu
const {spikeName: SPIKE_NAME, summaryNote: SUMMARY_NOTE, samples: RUN} = %%RUN_DATA%%;
const AB = %%ABUNDANCE_DATA%%;
const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]));
const num = (v, d = 0) => v === null || v === undefined ? "—" : v.toLocaleString("fr-FR", {minimumFractionDigits: d, maximumFractionDigits: d});
const share = (part, whole, d = 1) => whole && part !== null && part !== undefined ? num(100 * part / whole, d) + "\u202f%" : "—";
const names = AB.samples;
let current = names[0];
// Un seul réglage (rang, seuils) pour la vue d'ensemble et pour l'échantillon affiché
const setting = {rank: "species", minReads: AB.minReads, minPct: AB.minPct};
const taxonHtml = t => setting.rank === "species" ? `<i>${esc(t)}</i>` : esc(t);

function compute(sample) {
    const {minReads, minPct} = setting;
    const total = AB.totals[sample] || 0, shown = [];
    let restReads = 0, restCount = 0;
    Object.entries(AB.ranks[setting.rank]).forEach(([taxon, reads]) => {
        const n = reads[sample] || 0;
        if (!n || !total) return;
        const pct = 100 * n / total;
        if (n >= minReads && pct >= minPct) shown.push({taxon, reads: n, pct});
        else { restReads += n; restCount++; }
    });
    shown.sort((a, b) => b.reads - a.reads);
    return {shown, total, restReads, restCount, restPct: total ? 100 * restReads / total : 0, minReads, minPct};
}

function renderSample() {
    const s = current, d = RUN[s], i = names.indexOf(s);
    $("name").textContent = s;
    $("pos").textContent = (i + 1) + " / " + names.length;
    $("prev").disabled = i === 0;
    $("next").disabled = i === names.length - 1;
    $("mobile").value = s;
    document.querySelectorAll("#list button").forEach(b => b.setAttribute("aria-current", b.dataset.s === s));

    const part = (value, whole, label) => whole ? share(value, whole) + " " + label : "";
    const step = (label, value, detail) => `<div><dt>${label}</dt><dd>${num(value)}</dd><dd>${detail || "&nbsp;"}</dd></div>`;
    $("steps").innerHTML =
        step("Reads bruts", d.raw.reads) +
        step("Après Chopper", d.filt.reads, part(d.filt.reads, d.raw.reads, "des bruts")) +
        step("Reads hôte retirés", d.host, d.host === null ? "non recherché" : part(d.host, d.filt.reads, "des filtrés")) +
        step("Analysés par EMU", d.analysed, d.nohost > d.analysed ? "tirés parmi " + num(d.nohost) : d.analysed ? "tous" : "") +
        step("Classés par EMU", AB.classified[s], part(AB.classified[s], AB.analysed[s], "des analysés"));

    const line = (label, key, digits) => `<tr><td>${label}</td><td class="num">${num(d.raw[key], digits)}</td><td class="num">${num(d.filt[key], digits)}</td></tr>`;
    $("qc").innerHTML = `<table><thead><tr><th></th><th class="num">Avant Chopper</th><th class="num">Après Chopper</th></tr></thead><tbody>` +
        line("Reads", "reads") + line("Bases (Mb)", "mb", 1) + line("Longueur médiane (bp)", "len") +
        line("Q-score médian", "q", 1) + line("N50 (bp)", "n50") + "</tbody></table>";

    $("spike").innerHTML = !d.spike.length ? '<p class="empty">Aucun contrôle interne déclaré pour ce run.</p>' :
        `<table><thead><tr><th>Souche</th><th class="num">Reads</th><th class="num">% des classés</th></tr></thead><tbody>` +
        d.spike.map(x => `<tr${x.reads ? "" : ' class="zero"'}><td><i>${esc(x.name)}</i></td><td class="num">${num(x.reads)}</td><td class="num">${x.pct === null ? "—" : num(x.pct, 2) + "\u202f%"}</td></tr>`).join("") +
        `</tbody></table><p class="note">${esc(SPIKE_NAME)}</p>`;
    renderAbundance();
}

function renderAbundance() {
    const r = compute(current);
    const row = (label, pct, reads, cls) => `<tr class="${cls}"><td class="taxon">${label}</td><td class="bar"><div class="track"><div class="fill" style="width:${pct}%"></div></div></td><td class="num">${num(pct, 1)}\u202f%</td><td class="num">${num(reads)}</td></tr>`;
    if (!r.total) {
        $("abundance").innerHTML = `<p class="empty">${AB.classified[current] ? "Seul le contrôle interne a été trouvé." : "Aucun read classé."}</p>`;
    } else {
        $("abundance").innerHTML = `<table class="bars"><thead><tr><th>Taxon</th><th></th><th class="num">Abondance</th><th class="num">Reads</th></tr></thead><tbody>` +
            r.shown.map(x => row(taxonHtml(x.taxon), x.pct, x.reads, "")).join("") +
            (r.restCount ? row(`Sous les seuils (${r.restCount} ${r.restCount > 1 ? "taxons" : "taxon"})`, r.restPct, r.restReads, "rest") : "") + "</tbody></table>";
    }
    const isDefault = r.minReads === AB.minReads && r.minPct === AB.minPct;
    $("abnote").innerHTML = `Abondances calculées sur les <b>${num(r.total)} reads</b> classés hors contrôle interne. Taxons affichés : ≥ ${num(r.minReads)} reads et ≥ ${r.minPct.toLocaleString("fr-FR")}\u202f% (${isDefault ? "seuils par défaut" : "seuils modifiés"}).`;
}

// ── Vue d'ensemble (rubriques repliées) ─────────────────────────────────────
const PALETTE = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"];
const OTHER_COLOR = "#898781", BELOW_COLOR = "#d5d4cd";
const link = s => `<button type="button" class="link" data-s="${esc(s)}">${esc(s)}</button>`;
// Cadre commun des deux graphiques : graduations [hauteur en %, texte], une
// colonne par échantillon (contenu donné par column), noms inclinés au pied
const chart = (unit, ticks, column, head = "") =>
    `<div class="scroll"><div class="vplot" style="--n:${names.length};--foot:${Math.min(170, 26 + 5 * Math.max(...names.map(s => s.length)))}px"><p class="unit">${unit}</p>${head}` +
    `<div class="vrow varea">` + ticks.map(([y, label]) => `<div class="tick${y ? "" : " base"}" style="bottom:${y}%"><span>${label}</span></div>`).join("") +
    names.map(s => `<div class="vcol">${column(s)}</div>`).join("") + `</div>` +
    `<div class="vrow vfoot">${names.map(s => `<div>${link(s)}</div>`).join("")}</div></div></div>`;
const td = v => `<td class="num">${v}</td>`, th = v => `<th class="num">${v}</th>`;

function renderOverview() {
    $("all_summary").innerHTML = "<table><thead><tr><th>Échantillon</th>" +
        ["Reads bruts", "Après Chopper", "Reads hôte", "Sans l'hôte", "Analysés par EMU", "Classés par EMU"].map(th).join("") + "</tr></thead><tbody>" +
        names.map(s => { const d = RUN[s]; return `<tr><td>${link(s)}</td>` + td(num(d.raw.reads)) + td(num(d.filt.reads)) +
            td(d.host === null ? "—" : `${num(d.host)} (${share(d.host, d.filt.reads)})`) + td(num(d.nohost)) + td(num(d.analysed)) +
            td(`${num(AB.classified[s])} (${share(AB.classified[s], AB.analysed[s])})`) + "</tr>"; }).join("") + "</tbody></table>" +
        (SUMMARY_NOTE ? `<p class="note">${esc(SUMMARY_NOTE)}</p>` : "");

    // Échelle log : elle ne peut pas dessiner 0, qui est donc écrit en toutes lettres
    const top = Math.ceil(Math.log10(Math.max(10, ...names.map(s => RUN[s].raw.reads))));
    const ticks = Array.from({length: top + 1}, (_, i) => [100 * i / top, num(10 ** i)]);
    const bar = (s, label, v, color) => v ? `<div class="one" style="height:${Math.max(0.5, 100 * Math.log10(v) / top)}%;background:${color}" data-tip="${esc(s)}\n${label} : ${num(v)} reads"></div>` : `<div class="word">${v === 0 ? "0 read" : "—"}</div>`;
    $("all_qc").innerHTML = `<div class="legend"><span><span class="swatch" style="background:${PALETTE[0]}"></span>Avant Chopper</span><span><span class="swatch" style="background:${PALETTE[1]}"></span>Après Chopper</span></div>` +
        chart("Nombre de reads (échelle logarithmique)", ticks, s => bar(s, "Avant Chopper", RUN[s].raw.reads, PALETTE[0]) + bar(s, "Après Chopper", RUN[s].filt.reads, PALETTE[1])) +
        `<div class="scroll"><table><thead><tr><th rowspan="2">Échantillon</th><th class="grp" colspan="5">Avant Chopper</th><th class="grp" colspan="5">Après Chopper</th></tr><tr>` +
        ["Reads", "Mb", "Long. médiane", "Q médian", "N50"].concat(["Reads", "Mb", "Long. médiane", "Q médian", "N50"]).map(th).join("") + "</tr></thead><tbody>" +
        names.map(s => `<tr><td>${link(s)}</td>` + ["raw", "filt"].map(k => { const d = RUN[s][k]; return td(num(d.reads)) + td(num(d.mb, 1)) + td(num(d.len)) + td(num(d.q, 1)) + td(num(d.n50)); }).join("") + "</tr>").join("") + "</tbody></table></div>";
}

function renderOverviewAbundance() {
    // Couleur liée au taxon (ordre fixe) : changer les seuils ne repeint rien
    const colorOf = {};
    AB.order[setting.rank].slice(0, PALETTE.length).forEach((t, i) => colorOf[t] = PALETTE[i]);
    const results = names.map(s => [s, compute(s)]), used = new Set();
    let hasOther = false, hasBelow = false;
    const seg = (pct, color, tip) => `<div style="flex:${pct} 1 0;background:${color}" data-tip="${esc(tip)}"></div>`;
    const columns = Object.fromEntries(results.map(([s, r]) => {
        if (!r.total) return [s, `<div class="word">${AB.classified[s] ? "Uniquement le contrôle interne" : "Aucun read classé"}</div>`];
        const tip = x => `${x.taxon} : ${num(x.pct, 1)}\u202f% (${num(x.reads)} reads)`;
        const colored = AB.order[setting.rank].filter(t => t in colorOf).map(t => r.shown.find(x => x.taxon === t)).filter(Boolean);
        const others = r.shown.filter(x => !(x.taxon in colorOf));
        colored.forEach(x => used.add(x.taxon));
        if (others.length) hasOther = true;
        if (r.restCount) hasBelow = true;
        return [s, `<div class="segs">` + colored.map(x => seg(x.pct, colorOf[x.taxon], s + "\n" + tip(x))).join("") +
            (others.length ? seg(others.reduce((a, x) => a + x.pct, 0), OTHER_COLOR, s + "\nAutres taxons\n" + others.slice(0, 12).map(tip).join("\n") + (others.length > 12 ? "\n…" : "")) : "") +
            (r.restCount ? seg(r.restPct, BELOW_COLOR, `${s}\nSous les seuils : ${num(r.restPct, 1)}\u202f% (${num(r.restReads)} reads)`) : "") + "</div>"];
    }));
    // Part des reads classés, au-dessus de chaque barre : les barres vont toujours
    // jusqu'à 100 % des reads CLASSÉS, même quand peu de reads ont pu l'être.
    const head = `<div class="vrow vtop"><span class="rowname">Reads<br>classés (%)</span>` + names.map(s =>
        `<div data-tip="${esc(s)}\n${num(AB.classified[s])} reads classés sur ${num(AB.analysed[s])} analysés">${AB.analysed[s] ? num(100 * AB.classified[s] / AB.analysed[s], 1) : "—"}</div>`).join("") + "</div>";
    const key = (color, label) => `<span><span class="swatch" style="background:${color}"></span>${label}</span>`;
    $("all_ab").innerHTML = `<div class="legend">` + Object.keys(colorOf).filter(t => used.has(t)).map(t => key(colorOf[t], taxonHtml(t))).join("") +
        (hasOther ? key(OTHER_COLOR, "Autres taxons") : "") + (hasBelow ? key(BELOW_COLOR, "Sous les seuils") : "") + `</div>` +
        chart("Abondance (% des reads classés, contrôle interne exclu)", [0, 25, 50, 75, 100].map(v => [v, v + "\u202f%"]), s => columns[s], head);
    $("all_table").innerHTML = "<table><thead><tr><th>Échantillon</th><th>Taxon</th>" + th("Reads") + th("Abondance") + "</tr></thead><tbody>" +
        results.map(([s, r]) => (r.total ? r.shown.map(x => [taxonHtml(x.taxon), num(x.reads), num(x.pct, 1) + "\u202f%"]).concat(r.restCount ? [["Sous les seuils", num(r.restReads), num(r.restPct, 1) + "\u202f%"]] : [])
            : [[AB.classified[s] ? "Uniquement le contrôle interne" : "Aucun read classé", "—", "—"]])
            .map((c, i) => `<tr${i ? "" : ' class="first"'}><td>${i ? "" : link(s)}</td><td>${c[0]}</td>${td(c[1])}${td(c[2])}</tr>`).join("")).join("") + "</tbody></table>";
}

function select(sample, scroll) {
    current = sample;
    history.replaceState(null, "", "#" + encodeURIComponent(sample));
    renderSample();
    const active = document.querySelector('#list button[aria-current="true"]');
    if (scroll && active) {
        const ul = $("list"), top = active.offsetTop - ul.offsetTop;
        if (top < ul.scrollTop || top + active.offsetHeight > ul.scrollTop + ul.clientHeight) ul.scrollTop = top - ul.clientHeight / 2;
    }
}

function renderList() {
    const query = $("filter").value.trim().toLowerCase(), hits = names.filter(s => s.toLowerCase().includes(query));
    $("list").innerHTML = hits.map(s => `<li><button type="button" data-s="${esc(s)}" aria-current="${s === current}">${esc(s)}<span>${num(RUN[s].analysed)}</span></button></li>`).join("") ||
        '<li class="none">Aucun échantillon</li>';
}

function downloadCsv(samples, label) {
    const cell = v => '"' + String(v).replace(/^[=+@-]/, "'$&").replace(/"/g, '""') + '"', dec = (v, d) => v.toFixed(d).replace(".", ",");
    const lines = ["Echantillon;Rang;Taxon;Reads estimes;Abondance (%)"];
    samples.forEach(s => {
        const r = compute(s);
        if (!r.total) lines.push([cell(s), setting.rank, cell(AB.classified[s] ? "Uniquement le contrôle interne" : "Aucun read classé"), "", ""].join(";"));
        r.shown.forEach(x => lines.push([cell(s), setting.rank, cell(x.taxon), dec(x.reads, 1), dec(x.pct, 2)].join(";")));
        if (r.restCount) lines.push([cell(s), setting.rank, cell("Sous les seuils"), dec(r.restReads, 1), dec(r.restPct, 2)].join(";"));
    });
    const link = document.createElement("a");
    link.href = URL.createObjectURL(new Blob(["\ufeff" + lines.join("\r\n")], {type: "text/csv;charset=utf-8"}));
    link.download = `abondances_${label}_${setting.rank}.csv`;
    document.body.appendChild(link); link.click(); link.remove();
}

$("mobile").innerHTML = names.map(s => `<option value="${esc(s)}">${esc(s)}</option>`).join("");
$("list").addEventListener("click", e => { const b = e.target.closest("button"); if (b) select(b.dataset.s); });
$("mobile").addEventListener("change", e => select(e.target.value));
$("filter").addEventListener("input", renderList);
$("prev").addEventListener("click", () => select(names[names.indexOf(current) - 1], true));
$("next").addEventListener("click", () => select(names[names.indexOf(current) + 1], true));

function applySettings(source) {
    document.querySelectorAll("[data-k]").forEach(el => { if (el !== source) el.value = setting[el.dataset.k]; });
    renderAbundance();
    renderOverviewAbundance();
}
document.querySelectorAll("[data-k]").forEach(el => el.addEventListener("input", () => {
    setting[el.dataset.k] = el.dataset.k === "rank" ? el.value : Math.max(0, parseFloat(el.value) || 0);
    applySettings(el);
}));
document.querySelectorAll(".reset").forEach(b => b.addEventListener("click", () => {
    setting.minReads = AB.minReads; setting.minPct = AB.minPct;
    applySettings();
}));
// Un clic sur un nom d'échantillon de la vue d'ensemble l'affiche dans le cadre
document.querySelector(".folds").addEventListener("click", e => {
    const b = e.target.closest(".link");
    if (b) { select(b.dataset.s, true); document.querySelector(".result").scrollIntoView({behavior: "smooth"}); }
});
document.addEventListener("pointermove", e => {
    const mark = e.target.closest && e.target.closest("[data-tip]"), tip = $("tip");
    tip.style.display = mark ? "block" : "none";
    if (!mark) return;
    tip.textContent = mark.dataset.tip;
    tip.style.left = Math.min(e.clientX + 14, innerWidth - tip.offsetWidth - 8) + "px";
    tip.style.top = (e.clientY + 18 + tip.offsetHeight > innerHeight ? e.clientY - tip.offsetHeight - 10 : e.clientY + 18) + "px";
});
$("csvOne").addEventListener("click", () => downloadCsv([current], current));
$("csvAll").addEventListener("click", () => downloadCsv(names, "tous"));
let asked = ""; try { asked = decodeURIComponent(location.hash.slice(1)); } catch (e) { /* adresse mal formée : premier échantillon */ }
renderList();
renderOverview();
select(names.includes(asked) ? asked : names[0], true);
applySettings();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    main()
