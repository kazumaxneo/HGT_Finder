import csv
import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from gtdb_hgt.cli import main
from gtdb_hgt.gene_phylogenies import reverse_best_hits
from gtdb_hgt.io import lineage
from gtdb_hgt.storage import SpeciesHitStore


class GenePhylogenyTests(unittest.TestCase):
    def test_every_orf_gets_a_status_and_eligible_gene_gets_plot(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            run = root / "run"
            run.mkdir()
            taxa = {name: lineage(f"d__Bacteria;p__P;c__C;o__O;f__F;g__{genus};s__{genus} {name}")
                    for name, genus in [("Q", "Host"), ("A", "Host"), ("B", "Far"), ("C", "Other")]}
            store = SpeciesHitStore(run / "species_hits.sqlite", taxa, "genus", "genus", taxa["Q"])
            for i, tip in enumerate("ABC", 1):
                store.put("orf1", tuple(taxa[tip].values()), dict(genome_id=tip, sseqid=f"{tip}::p",
                                                               bitscore=500 - i, qcov=1, scov=1, pident=90, evalue=0))
            for orf, tips in (("orf4", "A"), ("orf5", "AB")):
                for tip in tips:
                    subject = f"{tip}::{orf}"
                    store.put(orf, tuple(taxa[tip].values()), dict(genome_id=tip, sseqid=subject,
                                                                bitscore=400, qcov=1, scov=1, pident=82, evalue=0))
            store.close()
            (run / "run.json").write_text(json.dumps(dict(query_genome="Q", query_taxonomy=taxa["Q"],
                                                         parameters={"evalue": 1e-10})), encoding="utf-8")
            (run / "orf_scores.tsv").write_text("orf_id\tgene\norf1\tgood\norf2\tno_hits\norf3\tmissing\norf4\tone\norf5\ttwo\n")
            (root / "query.faa").write_text(">orf1\nMEGH\n>orf2\nMPKF\n>orf4\nMEGH\n>orf5\nMEGH\n")
            refs = {f"{tip}::p": "orf1" for tip in "ABC"} | {"A::orf4": "orf4", "A::orf5": "orf5", "B::orf5": "orf5"}
            (root / "reference.faa").write_text("".join(f">{subject}\nMEGH\n" for subject in refs))
            (root / "host.nwk").write_text("(Q:1,A:1,B:1,C:1);\n")

            def fake_tree_command(command, stdout, **kwargs):
                if command[0] == "mafft":
                    stdout.write(Path(command[-1]).read_text())
                else:
                    tips = [line[1:] for line in Path(command[-1]).read_text().splitlines() if line.startswith(">")]
                    stdout.write("(" + ",".join(tip + ":1" for tip in tips) + ");\n")
                return subprocess.CompletedProcess(command, 0)

            out = root / "out"
            with patch("gtdb_hgt.gene_phylogenies.reverse_best_hits", return_value=refs), \
                 patch("gtdb_hgt.gene_phylogenies.subprocess.run", side_effect=fake_tree_command):
                main(["infer-phylogenies", "--run-dir", str(run), "--out", str(out),
                      "--host-tree", str(root / "host.nwk"), "--tree-jobs", "1",
                      "--query-faa", str(root / "query.faa"), "--reference-faa", str(root / "reference.faa")])
            with (out / "orf_status.tsv").open(newline="") as handle:
                statuses = {row["orf_id"]: row["status"] for row in csv.DictReader(handle, delimiter="\t")}
            self.assertEqual(statuses, {"orf1": "plotted", "orf2": "insufficient_references", "orf3": "no_query_sequence",
                                       "orf4": "insufficient_references", "orf5": "plotted"})
            payload = json.loads((out / "branch_distances/branch_distances.json").read_text(encoding="utf-8"))
            self.assertEqual(payload["orf_ids"], ["orf1", "orf2", "orf4", "orf5"])
            self.assertEqual(payload["blastp_only_orf_ids"], ["orf4"])
            self.assertEqual(payload["query_only_orf_ids"], ["orf2"])
            entries = {e["orf_id"]: e for e in payload["entries"]}
            self.assertEqual(entries["orf1"]["focus"], "A")
            self.assertEqual([p["pident"] for p in entries["orf1"]["points"] if p["tip"] != "Q"], [90, 90, 90])
            self.assertTrue(entries["orf2"]["query_only"])
            self.assertEqual([(p["tip"], p["host"], p["gene"]) for p in entries["orf2"]["points"]], [("Q", 0, None)])
            self.assertNotIn("orf2", payload["orf_tree_pages"])
            self.assertNotIn("tree_layout", entries["orf4"])
            self.assertNotIn("orf4", payload["orf_tree_pages"])
            self.assertEqual(entries["orf4"]["focus_source"], "nearest_blastp_distance")
            self.assertEqual(entries["orf4"]["points"][0]["pident"], 82)
            self.assertEqual(entries["orf5"]["tree_layout"]["tips"], 3)

    def test_reverse_search_rejects_ties_and_short_top_alignments(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)

            def fake_execute(command, log):
                if command[1] == "blastp":
                    path = Path(command[command.index("--out") + 1])
                    path.write_text("A\torf1\t500\t1\t100\t1\t100\t100\t100\n"
                                    "A\torf2\t500\t1\t100\t1\t100\t100\t100\n"
                                    "B\torf2\t510\t1\t46\t1\t46\t100\t100\n"
                                    "B\torf1\t500\t1\t100\t1\t100\t100\t100\n"
                                    "C\torf1\t500\t1\t100\t1\t100\t100\t100\n")

            with patch("gtdb_hgt.gene_phylogenies.execute", side_effect=fake_execute):
                best = reverse_best_hits({}, root / "query.faa", root, root, "diamond", 1, .8, 1e-10)
            self.assertEqual(best, {"C": "orf1"})
