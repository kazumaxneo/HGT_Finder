import tempfile
import unittest
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from gtdb_hgt.gene_context import cai, cai_weights, gene_context, hgt_neighbours, interval_gap, is_ribosomal_protein


def cds(start, end, strand, tag, product):
    return SeqFeature(FeatureLocation(start - 1, end, strand=strand), type="CDS",
                      qualifiers={"locus_tag": [tag], "product": [product]})


class GeneContextTests(unittest.TestCase):
    def genome(self, directory):
        # Ten "ribosomal" genes prefer GCC/AAG; gene x is AT rich and uses the rare codons.
        rp = "ATG" + "GCCAAG" * 10 + "TAA"
        odd = "ATG" + "GCAAAA" * 10 + "TAA"
        parts, features, genes, position = [], [], [], 1
        for i in range(10):
            parts.append(rp + "TTTTT")
            features.append(cds(position, position + len(rp) - 1, 1, f"rp{i}", f"50S ribosomal protein L{i + 1}"))
            genes.append(dict(orf_id=f"rp{i}", contig="c1", start=position, end=position + len(rp) - 1,
                              strand="1", product=f"50S ribosomal protein L{i + 1}", is_transposon="-", phage="-"))
            position += len(rp) + 5
        trna_start = position
        parts.append("G" * 70 + "TTTTT")
        features.append(SeqFeature(FeatureLocation(trna_start - 1, trna_start + 69, strand=1), type="tRNA"))
        position += 75
        x_start = position
        parts.append(str(Seq(odd).reverse_complement()) + "TTTTT")
        features.append(cds(x_start, x_start + len(odd) - 1, -1, "x", "hypothetical protein"))
        genes.append(dict(orf_id="x", contig="c1", start=x_start, end=x_start + len(odd) - 1, strand="-1",
                          product="hypothetical protein", is_transposon="IS (IS5)", phage="-"))
        record = SeqRecord(Seq("".join(parts)), id="c1", name="c1", annotations={"molecule_type": "DNA",
                                                                               "topology": "circular"})
        record.features = features
        path = Path(directory) / "query.gbk"
        SeqIO.write(record, path, "genbank")
        return path, genes, odd, rp

    def test_values_follow_sequences_and_features(self):
        with tempfile.TemporaryDirectory() as directory:
            path, genes, odd, rp = self.genome(directory)
            values, summary = gene_context(path, genes)
        self.assertEqual(summary["cai_reference_genes"], 10)
        self.assertEqual(summary["trna_genes"], 1)
        x = values["x"]
        self.assertAlmostEqual(x["gene_gc"], 100 * (odd.count("G") + odd.count("C")) / len(odd))
        self.assertAlmostEqual(values["rp0"]["gene_gc"], 100 * (rp.count("G") + rp.count("C")) / len(rp))
        self.assertLess(x["gc_delta"], 0)
        self.assertLess(x["gc3_delta"], 0)
        self.assertLess(x["cai"], .2)
        self.assertGreater(values["rp0"]["cai"], .95)
        self.assertEqual(x["trna_distance_bp"], 5)
        self.assertEqual(x["mobile_distance_bp"], 0)
        self.assertEqual(values["rp9"]["mobile_distance_bp"], 5 + 75)
        self.assertEqual(values["rp0"]["mobile_distance_bp"], 5)  # circular wrap past the contig end

    def test_helpers(self):
        self.assertEqual(interval_gap(10, 20, 15, 30), 0)
        self.assertEqual(interval_gap(10, 20, 31, 40), 10)
        self.assertEqual(interval_gap(5, 10, 90, 95, length=100), 9)
        self.assertTrue(is_ribosomal_protein("30S ribosomal protein S12"))
        self.assertTrue(is_ribosomal_protein("50S ribosomal protein L7/L12"))
        self.assertFalse(is_ribosomal_protein("50S ribosomal protein L11 methyltransferase"))
        self.assertFalse(is_ribosomal_protein("non-ribosomal peptide synthetase"))
        weights = cai_weights(["ATGGCCGCCGCC"])
        self.assertEqual(weights["GCC"], 1)
        self.assertLess(cai("ATGGCAGCA", weights), cai("ATGGCCGCC", weights))

    def test_hgt_neighbours_count_flanking_calls(self):
        genes = [dict(orf_id=f"g{i}", contig="c", start=i * 100 + 1, end=i * 100 + 90) for i in range(12)]
        calls = {f"g{i}": "hgt_candidate" for i in (0, 3, 5, 11)}
        counts = hgt_neighbours(genes, calls)
        self.assertEqual(counts["g5"], 2)
        self.assertEqual(counts["g3"], 2)
        self.assertEqual(counts["g10"], 2)
        self.assertEqual(counts["g11"], 0)
    def test_report_formats_saved_values(self):
        from gtdb_hgt.report import context_number, format_context
        self.assertEqual(context_number("1200.0"), 1200)
        self.assertEqual(context_number(""), None)
        self.assertAlmostEqual(context_number("41.389"), 41.389)
        self.assertEqual(format_context(1200, "int"), "1,200")
        self.assertEqual(format_context(-1.23, "signed"), "-1.2")
        self.assertEqual(format_context(2.0, "signed"), "+2.0")
        self.assertEqual(format_context(41.389, "pct"), "41.4")
        self.assertEqual(format_context(None, "f3"), "NA")


if __name__ == "__main__":
    unittest.main()
