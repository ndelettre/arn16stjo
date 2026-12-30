#!/usr/bin/env python3
"""
test_bin.py
-----------
Tests unitaires des scripts de bin/. Chaque test lance le script comme
le fait le pipeline (en ligne de commande) sur de petits fichiers écrits dans
un dossier temporaire, et compare le résultat à une valeur calculée à la main.

Usage (depuis la racine du dépôt ; pandas est nécessaire pour spike_in_counts.py) :
    python3 -m unittest discover -s tests -v
"""

import csv
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
import unittest

BIN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin")

EMU_HEADER = ["tax_id", "abundance", "species", "genus", "family", "estimated counts"]


def run(script, *args):
    result = subprocess.run([sys.executable, os.path.join(BIN, script), *map(str, args)],
                            capture_output=True, text=True)
    if result.returncode != 0:
        raise AssertionError(f"{script} a échoué :\n{result.stderr}")
    return result


class ScriptTest(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def path(self, name):
        return os.path.join(self.dir, name)

    def write(self, name, text):
        with open(self.path(name), "w", encoding="utf-8") as out:
            out.write(text)
        return self.path(name)

    def write_tsv(self, name, rows):
        return self.write(name, "".join("\t".join(map(str, row)) + "\n" for row in rows))

    def read(self, name):
        with open(self.path(name), encoding="utf-8") as handle:
            return handle.read()

    def read_tsv(self, name):
        return list(csv.DictReader(self.read(name).splitlines(), delimiter="\t"))


class SubsampleTest(ScriptTest):

    def fastq(self, n):
        return "".join(f"@read{i}\nACGT\n+\nIIII\n" for i in range(n))

    def subsample(self, source, max_reads, output="out.fastq"):
        args = ["--input", source, "--max-reads", max_reads, "--sample", "s", "--stats", self.path("s.tsv")]
        if output:
            args += ["--output", self.path(output)]
        run("subsample_fastq.py", *args)
        return self.read_tsv("s.tsv")[0]

    def test_tirage(self):
        stats = self.subsample(self.write("in.fastq", self.fastq(100)), 30)
        self.assertEqual(stats, {"sample": "s", "reads_nohost": "100", "reads_emu": "30", "subsampled": "oui"})
        ids = [int(line[5:]) for line in self.read("out.fastq").splitlines()[::4]]
        self.assertEqual(len(set(ids)), 30)        # sans remise
        self.assertEqual(ids, sorted(ids))         # ordre d'origine conservé

    def test_tirage_reproductible(self):
        source = self.write("in.fastq", self.fastq(100))
        self.subsample(source, 30, "a.fastq")
        self.subsample(source, 30, "b.fastq")
        self.assertEqual(self.read("a.fastq"), self.read("b.fastq"))

    def test_moins_de_reads_que_le_maximum(self):
        stats = self.subsample(self.write("in.fastq", self.fastq(10)), 30)
        self.assertEqual((stats["reads_emu"], stats["subsampled"]), ("10", "non"))
        self.assertEqual(self.read("out.fastq"), self.fastq(10))

    def test_comptage_seul(self):
        stats = self.subsample(self.write("in.fastq", self.fastq(10)), 0, output=None)
        self.assertEqual((stats["reads_nohost"], stats["reads_emu"]), ("10", "10"))

    def test_fastq_vide(self):
        stats = self.subsample(self.write("in.fastq", ""), 30)
        self.assertEqual((stats["reads_nohost"], stats["reads_emu"]), ("0", "0"))
        self.assertEqual(self.read("out.fastq"), "")

    def test_entree_gzip(self):
        with gzip.open(self.path("in.fastq.gz"), "wt") as out:
            out.write(self.fastq(10))
        self.assertEqual(self.subsample(self.path("in.fastq.gz"), 4)["reads_emu"], "4")


class EmptyTableTest(ScriptTest):

    def test_table_vide(self):
        taxonomy = self.write_tsv("taxonomy.tsv", [["tax_id", "species", "genus", "family"],
                                                   ["1280", "Staphylococcus aureus", "Staphylococcus", "Staphylococcaceae"]])
        run("emu_empty_table.py", "--taxonomy", taxonomy, "--unmapped", 42, "--output", self.path("out.tsv"))
        rows = self.read_tsv("out.tsv")
        self.assertEqual(list(rows[0]), EMU_HEADER)
        self.assertEqual({r["tax_id"]: float(r["estimated counts"]) for r in rows},
                         {"unmapped": 42, "mapped_filtered": 0, "mapped_unclassified": 0})


class SpikeInTest(ScriptTest):

    def test_comptes_et_pourcentages(self):
        # 200 reads analysés, 100 classés, dont 20 + 5 pour le contrôle interne
        self.write_tsv("s1_rel-abundance.tsv", [
            EMU_HEADER,
            [1280, 0.75, "Staphylococcus aureus", "Staphylococcus", "Staphylococcaceae", 75.0],
            [332249, 0.20, "Truepera radiovictrix", "Truepera", "Trueperaceae", 20.0],
            [1, 0.05, "Allobacillus salarius", "Allobacillus", "Bacillaceae", 5.0],
            ["unmapped", 0, "", "", "", 90.0],
            ["mapped_filtered", 0, "", "", "", 10.0],
            ["mapped_unclassified", 0, "", "", "", 0.0]])
        run("spike_in_counts.py", "--control", "Test", "--species",
            "Truepera radiovictrix,Allobacillus halotolerans",
            "--output", self.path("out.tsv"), self.path("s1_rel-abundance.tsv"))
        rows = {r["species"]: r for r in self.read_tsv("out.tsv")}
        truepera = rows["Truepera radiovictrix"]
        self.assertEqual([float(truepera[c]) for c in ("estimated_reads", "pct_classified", "pct_total")],
                         [20, 20, 10])
        self.assertEqual(float(rows["Allobacillus halotolerans"]["estimated_reads"]), 0)
        # Espèce voisine du contrôle : signalée à part, non attendue
        other = rows["Allobacillus (autres espèces)"]
        self.assertEqual((float(other["estimated_reads"]), other["expected"]), (5, "non"))


class BasecallingInfoTest(ScriptTest):
    MODEL = "dna_r10.4.1_e8.2_400bps_sup@v5.2.0"
    DORADO = ("@r{i}\tqs:f:23.9\tch:i:{ch}\tst:Z:{t}\tf5:Z:FBF11032_45872f2d_5161c240_5.pod5\tdx:i:0"
              "\tRG:Z:{run}_{model}_barcode24\tMM:Z:C+m?,1,2\nACGT\n+\nIIII\n")

    def info(self, text):
        run("basecalling_info.py", "--input", self.write("in.fastq", text), "--sample", "s",
            "--output", self.path("out.tsv"))
        return self.read_tsv("out.tsv")

    def test_en_tetes_dorado(self):
        reads = [(60, "2026-06-03T20:00:35Z"), (12, "2026-06-03T19:00:00Z"), (60, "2026-06-04T08:00:00Z")]
        rows = self.info("".join(self.DORADO.format(i=i, ch=ch, t=t, run="45872f2d-1396", model=self.MODEL)
                                 for i, (ch, t) in enumerate(reads)))
        self.assertEqual(rows, [{
            "sample": "s", "basecall_model": self.MODEL, "flow_cell": "FBF11032", "run_id": "45872f2d-1396",
            "reads": "3", "channels": "2", "first_read": "2026-06-03T19:00:00Z", "last_read": "2026-06-04T08:00:00Z"}])

    def test_en_tetes_minknow(self):
        row, = self.info("@r1 runid=abc sampleid=x ch=7 start_time=2026-06-03T20:00:35Z flow_cell_id=FBF1 "
                         f"basecall_model_version_id={self.MODEL}\nACGT\n+\nIIII\n")
        self.assertEqual((row["basecall_model"], row["flow_cell"], row["run_id"], row["channels"]),
                         (self.MODEL, "FBF1", "abc", "1"))

    def test_deux_modeles_dans_un_meme_fichier(self):
        other = self.MODEL.replace("sup", "hac")
        rows = self.info("".join(self.DORADO.format(i=i, ch=1, t="2026-06-03T20:00:35Z", run="abc", model=m)
                                 for i, m in enumerate([self.MODEL, other, self.MODEL])))
        self.assertEqual([(r["basecall_model"], r["reads"]) for r in rows], [(self.MODEL, "2"), (other, "1")])

    def test_en_tetes_sans_information(self):
        row, = self.info("@r1\nACGT\n+\nIIII\n")
        self.assertEqual((row["basecall_model"], row["run_id"], row["reads"]), ("", "", "1"))

    def test_fastq_vide(self):
        row, = self.info("")
        self.assertEqual((row["sample"], row["reads"]), ("s", "0"))


class ReportTest(ScriptTest):

    def nanostat(self, sample, stage, reads):
        self.write_tsv(f"{sample}_{stage}_nanostat.tsv", [
            ["Metrics", "dataset"], ["number_of_reads", float(reads)], ["number_of_bases", reads * 1500.0],
            ["median_read_length", 1500.0], ["median_qual", 15.0], ["n50", 1500.0]])

    def report(self, *extra):
        run("report.py", "--input-dir", self.dir, "--output", self.path("r.html"),
            "--spike-name", "Spike-in test", "--spike-species", "Truepera radiovictrix", *extra)
        page = self.read("r.html")
        data = {name: json.loads(re.search(rf"^const {name} = (.*);$", page, re.M).group(1))
                for name in ("QC", "AB")}
        return page, data

    def sample(self, name, raw, filtered, emu_rows):
        self.nanostat(name, "raw", raw)
        self.nanostat(name, "filtered", filtered)
        self.write_tsv(f"{name}_subsample.tsv", [["sample", "reads_nohost", "reads_emu", "subsampled"],
                                                 [name, filtered, filtered, "non"]])
        self.write_tsv(f"{name}_rel-abundance.tsv", [EMU_HEADER] + emu_rows)

    def setUp(self):
        super().setUp()
        # barcode2 : 100 reads analysés, 10 classés (90 % non classés), dont 2
        # du contrôle interne ; barcode10 : aucun read après Chopper
        self.sample("barcode2", 120, 100, [
            [1280, 0.8, "Staphylococcus aureus", "Staphylococcus", "Staphylococcaceae", 8.0],
            [332249, 0.2, "Truepera radiovictrix", "Truepera", "Trueperaceae", 2.0],
            ["unmapped", 0, "", "", "", 90.0]])
        self.sample("barcode10", 50, 0, [["unmapped", 0, "", "", "", 0.0]])
        self.write_tsv("spike_in_counts.tsv", [
            ["sample", "control", "species", "expected", "estimated_reads", "pct_classified", "pct_total"],
            ["barcode2", "Spike-in test", "Truepera radiovictrix", "oui", 2.0, 20.0, 2.0],
            ["barcode10", "Spike-in test", "Truepera radiovictrix", "oui", 0.0, 0.0, 0.0]])

    def test_donnees_du_rapport(self):
        _, data = self.report()
        self.assertEqual(data["AB"]["samples"], ["barcode2", "barcode10"])  # tri naturel
        self.assertEqual(data["QC"]["raw"], [120, 50])
        self.assertEqual(data["QC"]["filtered"], [100, 0])
        self.assertEqual(data["AB"]["classified"], {"barcode2": 10, "barcode10": 0})

    def test_controle_interne_retire_des_abondances(self):
        page, data = self.report()
        self.assertEqual(data["AB"]["totals"]["barcode2"], 8)
        self.assertEqual(data["AB"]["ranks"]["species"], {"Staphylococcus aureus": {"barcode2": 8}})
        self.assertIn("Truepera radiovictrix", page)  # section « Contrôle interne »

    def test_part_non_classee_et_barcode_vide(self):
        # C5 / C6 : données du bandeau « Reads classés » et des mentions « 0 read »
        _, data = self.report()
        self.assertEqual(data["AB"]["analysed"], {"barcode2": 100, "barcode10": 0})

    def test_seuils_par_defaut_dans_les_parametres(self):
        # C8 : les seuils du run restent écrits dans le rapport archivé
        page, data = self.report("--min-reads", 20, "--min-pct", 0.5)
        self.assertIn("<th>Seuils d'affichage par défaut</th><td>≥ 20 reads et ≥ 0,5 %</td>", page)
        self.assertEqual((data["AB"]["minReads"], data["AB"]["minPct"]), (20, 0.5))

    def test_controle_interne_lu_dans_le_tsv(self):
        # Des valeurs différentes de la table EMU : le rapport doit afficher
        # celles du TSV, sans les recalculer
        path = self.path("spike_in_counts.tsv")
        self.write("spike_in_counts.tsv", self.read(path).replace("2.0\t20.0", "77.0\t33.33"))
        page, _ = self.report()
        self.assertIn('77 <span class="sub">(33,33 %)</span>', page)
        self.assertIn('0 <span class="sub">(<span class="dash">—</span>)</span>', page)  # barcode10

    def test_parametres_affiches_et_echappes(self):
        page, _ = self.report("--param", "Dossier FASTQ=/data/<run>")
        self.assertIn("/data/&lt;run&gt;", page)

    def test_tracabilite_du_basecalling(self):
        header = ["sample", "basecall_model", "flow_cell", "run_id", "reads", "channels", "first_read", "last_read"]
        self.write_tsv("barcode2_basecalling.tsv", [
            header, ["barcode2", "modele_sup", "FC1", "run1", 120, 5, "2026-06-03T20:00:35Z", "2026-06-04T08:00:00Z"]])
        self.write_tsv("barcode10_basecalling.tsv", [header, ["barcode10", "", "", "", 50, "", "", ""]])
        page, _ = self.report()
        self.assertIn("<td>modele_sup</td><td>FC1</td><td>run1</td><td>03/06/2026 20:00</td>", page)
        self.assertIn("non renseigné", page)                       # jamais deviné
        self.assertIn('<span class="sub">(barcode10)</span>', page)  # plusieurs origines : détail

    def test_versions_des_outils(self):
        versions = self.write("versions.yml", 'EMU: "3.6.2"\nminimap2 (hôte): "2.31-r1302"\n')
        page, _ = self.report("--versions", versions)
        self.assertIn('<span class="soft-tag">EMU 3.6.2</span>', page)
        self.assertIn('<span class="soft-tag">minimap2 (hôte) 2.31-r1302</span>', page)

    def test_gabarit_entierement_rempli(self):
        self.assertNotIn("%%", self.report()[0])


if __name__ == "__main__":
    unittest.main()
