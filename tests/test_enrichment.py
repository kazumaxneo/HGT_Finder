import json
import re
import tempfile
import unittest
from pathlib import Path

from gtdb_hgt.enrichment import enrichment_data, enrichment_panel, gene_sets, load_functional, read_emapper

HEADER = ("#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\t"
          "Preferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\t"
          "KEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs\n")


def line(query, cog, gos, ko, pathways, pfam, name="-"):
    return "\t".join([query, "x", "1e-50", "100", "-", "-", cog, "desc", name, gos, "-", ko, pathways, "-", "-",
                      "-", "-", "-", "-", "-", pfam]) + "\n"


OBO = """format-version: 1.2

[Term]
id: GO:0000001
name: defense response
namespace: biological_process
alt_id: GO:0000009

[Term]
id: GO:0000002
name: DNA binding
namespace: molecular_function

[Typedef]
id: part_of
name: part of
"""


class EnrichmentDataTests(unittest.TestCase):
    def files(self, directory):
        path = Path(directory) / "q.emapper.annotations"
        path.write_text("## emapper-2.1.12\n## command\n" + HEADER
                        + line("a", "V", "GO:0000001,GO:0000002", "ko:K00001", "ko00010,map00010", "PF1", "cas1")
                        + line("b", "LV", "GO:0000009", "ko:K00001", "map00010", "PF1")
                        + line("c", "S", "-", "-", "-", "-")
                        + line("z", "K", "GO:0000002", "-", "-", "-"), encoding="utf-8")
        obo = Path(directory) / "go.obo"
        obo.write_text(OBO, encoding="utf-8")
        names = Path(directory) / "kegg.tsv"
        names.write_text("path:map00010\tGlycolysis / Gluconeogenesis\n", encoding="utf-8")
        return path, obo, names

    def test_terms_are_grouped_by_database_with_names(self):
        with tempfile.TemporaryDirectory() as directory:
            path, obo, names = self.files(directory)
            functional = load_functional(path, obo, [names])
        self.assertEqual(functional["source"], "emapper-2.1.12")
        payload = enrichment_data(functional["annotations"], ["a", "b", "c"], go_terms=functional["go_terms"],
                                  names=functional["names"])
        databases = {d["name"]: d for d in payload["databases"]}
        self.assertEqual(databases["GO biological process"]["terms"], [["GO:0000001", "defense response"]])
        self.assertEqual(databases["GO biological process"]["genes"], [[0, [0]], [1, [0]]])  # alt_id merged
        self.assertNotIn("GO molecular function", databases)  # one gene only after excluding z
        self.assertEqual(databases["KEGG pathway"]["terms"], [["map00010", "Glycolysis / Gluconeogenesis"]])
        self.assertEqual(databases["KEGG orthology"]["terms"], [["K00001", ""]])
        cog = databases["COG category"]
        self.assertEqual(cog["annotated"], 3)
        self.assertEqual(cog["genes"], [[0, [0]], [1, [0]], [2, []]])  # gene c (S only) stays in the background
        self.assertEqual(cog["terms"], [["V", "Defense mechanisms"]])

    def test_panel_embeds_gene_sets(self):
        with tempfile.TemporaryDirectory() as directory:
            path, _, _ = self.files(directory)
            functional = load_functional(path)
        scores = [dict(orf_id="a", gene="cas1", orf_score=0.5, quality_status="pass", flags=""),
                  dict(orf_id="b", gene="", orf_score=0.2, quality_status="pass", flags=""),
                  dict(orf_id="c", gene="", orf_score=None, quality_status="pass", flags="")]
        grades = {"a": "hgt_candidate", "b": "hgt_candidate", "c": "vertical_compatible"}
        predictions = {"a": "HGT", "b": "HGT (limited support)", "c": "Orthologous"}
        sets = {key: ids for key, _, _, ids in gene_sets(scores, grades, predictions, 0.15)}
        self.assertEqual(sets["hgt_all"], ["a", "b"])
        self.assertEqual(sets["hgt_standard"], ["a"])
        self.assertEqual(sets["hgt_high"], ["a"])
        self.assertEqual(sets["hgt_limited"], ["b"])
        page = enrichment_panel(functional, scores, grades, predictions, 0.15)
        self.assertIn('<h2 id="enrichment-heading">Functional enrichment</h2>', page)
        self.assertIn('<option value="hgt_all"', page)
        data = json.loads(re.search(r'data-role="data">(.*?)</script>', page).group(1))
        self.assertEqual(data["labels"], ["cas1", "b", "c"])
        self.assertEqual([s["genes"] for s in data["sets"] if s["key"] == "hgt_all"], [[0, 1]])

    def test_high_confidence_requires_the_score_boundary_quality_and_primary_rbh(self):
        baseline = dict(orf_score=0.30, quality_status="pass", flags="")
        scores = [dict(baseline, orf_id="boundary"),
                  dict(baseline, orf_id="below", orf_score=0.299),
                  dict(baseline, orf_id="quality", quality_status="low_top_hit_quality"),
                  dict(baseline, orf_id="fallback", flags="extra;rbh_50pct_fallback"),
                  dict(baseline, orf_id="limited")]
        grades = {row["orf_id"]: "hgt_candidate" for row in scores}
        predictions = {orf: "HGT" for orf in grades}
        predictions["limited"] = "HGT (limited support)"
        sets = {key: ids for key, _, _, ids in gene_sets(scores, grades, predictions, 0.15)}
        self.assertEqual(sets["hgt_high"], ["boundary"])

    def test_rejects_other_tables(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "x.tsv"
            path.write_text("#query\tfoo\nq\t1\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                read_emapper(path)


if __name__ == "__main__":
    unittest.main()
