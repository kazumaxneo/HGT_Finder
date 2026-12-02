import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from gtdb_hgt.branch_distances import parse_focal_points, plot_branch_distances
from gtdb_hgt.cli import main


class BranchDistanceTests(unittest.TestCase):
    def fixture(self, base, scored=False):
        folder = base / "trees" / "orf1"
        folder.mkdir(parents=True)
        host = "((Q:0.1,A:0.2):0.3,(B:0.1,C:0.2,D:0.4,H:0.1):0.2);"
        gene = "((Q:0.02,B:0.01):0.1,(A:0.5,C:0.2,D:0.3,G:0.1):0.1);"
        (folder / "host.nwk").write_text(host)
        (folder / "gene.nwk").write_text(gene)
        with (folder / "tips.tsv").open("w", encoding="utf-8") as table:
            table.write("tip_id\trole\tgtdb_taxonomy\tbitscore\tidentity\n")
            for tip, genus, score in [("Q", "Host", 0), ("A", "Host" if scored else "Far", 410),
                                      ("B", "Host" if scored else "Extra", 320), ("C", "Far", 320),
                                      ("D", "", 990), ("H", "Far", 999), ("G", "Far", 300)]:
                role = "query" if tip == "Q" else ""
                bitscore = score if scored else ""
                identity = "94.25" if tip == "B" else ""
                table.write(f"{tip}\t{role}\td__Bacteria;p__P;c__C;o__O;f__F;g__{genus};s__{genus} {tip}\t{bitscore}\t{identity}\n")
        return folder

    def test_cli_computes_branch_distances_without_same_genus(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            folder = self.fixture(base)
            output = base / "out"
            main(["branch-distances", "--phylogeny-dir", str(folder.parent), "--out", str(output),
                  "--focus", "orf1=B"])
            data = json.loads((output / "branch_distances.json").read_text(encoding="utf-8"))
            entry = data["entries"][0]
            self.assertEqual(data["shared_reference_tips"], 4)
            self.assertEqual(entry["focus"], "B")
            self.assertEqual(entry["focus_source"], "manual")
            points = {point["tip"]: point for point in entry["points"]}
            self.assertEqual(set(points), set("QABCD"))
            self.assertAlmostEqual(points["B"]["host"], .7)
            self.assertAlmostEqual(points["B"]["gene"], .03)
            self.assertEqual(points["B"]["pident"], 94.25)
            self.assertIsNone(points["A"]["pident"])
            self.assertEqual(points["Q"]["host"], 0)
            self.assertEqual(points["Q"]["gene"], 0)

    def test_shared_host_and_safe_report_text(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            folder = self.fixture(base)
            host = folder / "host.nwk"
            shared = base / "shared.nwk"
            host.replace(shared)
            out = base / "out"
            unsafe = "</script><script>test</script> /* SCRIPT */"
            plot_branch_distances(folder.parent, out, host_tree=shared, labels={"orf1": {"gene": unsafe}})
            page = (out / "index.html").read_text(encoding="utf-8")
            self.assertNotIn("</script><script>test</script>", page)
            self.assertIn("/* SCRIPT */", page)
            data = json.loads((out / "branch_distances.json").read_text(encoding="utf-8"))
            self.assertEqual(data["entries"][0]["focus"], "B")
            self.assertEqual(data["entries"][0]["focus_source"], "nearest_gene_distance")

    def test_analysis_links_supplied_tree_report_by_default(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            folder = self.fixture(base, scored=True)
            (base / "genes.tsv").write_text("orf_id\tcontig\tstart\tend\norf1\tc\t1\t300\n")
            (base / "tax.tsv").write_text("Q\td__Bacteria;p__P;c__C;o__O;f__F;g__Host;s__Host Q\n"
                                          "A\td__Bacteria;p__P;c__C;o__O;f__F;g__Far;s__Far A\n")
            (base / "hits.tsv").write_text("orf1\tA::p\t95\t100\t0\t0\t1\t100\t1\t100\t0\t480\t100\t100\n")
            (base / "self.tsv").write_text("orf1\torf1\t100\t100\t0\t0\t1\t100\t1\t100\t0\t500\t100\t100\n")
            output = base / "out"
            main(["analyze", "--phylogeny-dir", str(folder.parent), "--out", str(output),
                  "--hits", str(base / "hits.tsv"), "--self-hits", str(base / "self.tsv"),
                  "--genes", str(base / "genes.tsv"), "--taxonomy", str(base / "tax.tsv"),
                  "--query-genome", "Q", "--missing-close", "na", "--hit-mode", "forward", "--distribution-orf", "orf1"])
            page = (output / "report.html").read_text(encoding="utf-8")
            self.assertIn('["Branch lengths","branch_distances/index.html?orf=orf1"]', page)
            self.assertIn('["Hit distribution","hit_distributions/index.html?orf=orf1"]', page)
            self.assertIn('"cells":["Unknown","orf1",""', page)
            self.assertIn('"zoom_columns":[1]', page)
            self.assertIn('data-sort-column="0">Prediction', page)
            self.assertIn('data-role="classification"', page)
            self.assertNotIn('data-role="hgt-only"', page)
            self.assertIn('<html lang="en">', page)
            self.assertIn('>Orthologous (', page)
            self.assertIn('>HGT (', page)
            self.assertIn('>Unknown (', page)
            self.assertIn('inheritance_call', (output / "orf_scores.tsv").read_text(encoding="utf-8").splitlines()[0])
            self.assertTrue((output / "branch_distances/index.html").exists())
            plot = (output / "branch_distances/index.html").read_text(encoding="utf-8")
            self.assertIn('<h1 id="call-banner"', plot)
            self.assertIn('href="../report.html">Back to main page</a>', plot)
            self.assertNotIn('id="plot-heading"', plot)
            data = json.loads((output / "branch_distances/branch_distances.json").read_text(encoding="utf-8"))
            self.assertEqual(data["entries"][0]["focus"], "B")
            self.assertEqual(data["entries"][0]["focus_source"], "nearest_gene_distance")

    def test_large_reports_link_to_each_gene_page(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            folder = self.fixture(base, scored=True)
            shutil.copytree(folder, folder.parent / "orf 2")
            out = base / "out"
            labels = {"orf1": {"gene": "control", "inheritance_call": "vertical_compatible", "self_bitscore": "500"},
                      "orf 2": {"gene": "comparison", "inheritance_call": "hgt_candidate"}}
            with patch("gtdb_hgt.branch_distances.ORFS_PER_PAGE", 1):
                result = plot_branch_distances(folder.parent, out, orfs=list(labels), labels=labels)
            self.assertEqual(result["orf_pages"], {"orf1": "pages/001.html", "orf 2": "pages/002.html"})
            index = (out / "index.html").read_text(encoding="utf-8")
            self.assertIn('["Branch lengths","pages/002.html?orf=orf%202"]', index)
            self.assertIn('"page_size":20', index)
            self.assertIn('<select data-role="page-size"><option value="10">10</option><option value="20" selected>20</option>', index)
            self.assertIn('<option value="1000">1,000</option>', index)
            self.assertIn('data-role="classification"', index)
            self.assertIn('<option value="hgt_candidate">HGT (1)</option>', index)
            self.assertIn('"id":"orf 2","classification":"hgt_candidate","cells":["HGT","orf 2"', index)
            self.assertIn('href="../index.html">Back to main page</a>', (out / "pages/002.html").read_text(encoding="utf-8"))
            data = json.loads((out / "branch_distances.json").read_text(encoding="utf-8"))
            self.assertEqual([entry["orf_id"] for entry in data["entries"]], list(labels))
            self.assertEqual(data["orf_tree_pages"], {"orf1": "gene_trees/00001.html", "orf 2": "gene_trees/00002.html"})
            self.assertIn('["Gene tree","pages/002.html?orf=orf%202#inline-tree"]', index)
            control = data["entries"][0]
            self.assertEqual(control["prediction"], "Orthologous")
            self.assertEqual(control["tree_layout"]["tips"], 6)
            self.assertEqual(control["tree_page"], "../gene_trees/00001.html")
            normalized = next(p for p in control["points"] if p["bitscore"] is not None)
            self.assertEqual(normalized["normalized_bitscore"], normalized["bitscore"] / 500)
            self.assertEqual(data["entries"][1]["prediction"], "HGT")
            self.assertEqual(data["entries"][1]["tree_page"], "../gene_trees/00002.html")
            layout = data["entries"][1]["tree_layout"]
            self.assertEqual(layout["tips"], 6)
            self.assertEqual(layout["unplotted_tips"]["G"]["taxonomy"][5], "g__Far")
            plot = (out / "pages/002.html").read_text(encoding="utf-8")
            self.assertIn('id="inline-tree"', plot)
            self.assertIn('"tree_layout":', plot)
            tree = out / data["orf_tree_pages"]["orf 2"]
            self.assertIn('id="tree-plot"', tree.read_text(encoding="utf-8"))
            self.assertEqual(tree.with_suffix(".nwk").read_bytes(), (folder / "gene.nwk").read_bytes())

    def test_rejects_incomplete_branch_lengths_and_invalid_focus(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            folder = self.fixture(base)
            with self.assertRaisesRegex(ValueError, "must be a shared reference tip"):
                plot_branch_distances(folder.parent, base / "out", focus={"orf1": "Q"})
            (folder / "gene.nwk").write_text("(Q,A:0.2);")
            with self.assertRaisesRegex(ValueError, "branch lengths"):
                plot_branch_distances(folder.parent, base / "out")
        with self.assertRaisesRegex(ValueError, "once per ORF"):
            parse_focal_points(["orf=A", "orf=B"])
