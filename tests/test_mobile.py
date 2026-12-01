import csv
from pathlib import Path
import tempfile
import unittest

from gtdb_hgt.mobile import annotate_mobile


class MobileAnnotationTests(unittest.TestCase):
    def test_matches_cds_by_contig_and_minimum_overlap(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "assembly.fna"
            source.write_text(">chr description\n" + "ACGT" * 250 + "\n>plasmid\n" + "ACGT" * 250 + "\n")
            raw = root / "raw"
            (raw / "isescan").mkdir(parents=True)
            (raw / "isescan/query.gff").write_text(
                "chr\tISEScan\tinsertion_sequence\t100\t200\t.\t-\t.\tfamily=IS4\n"
                "chr\tISEScan\tterminal_inverted_repeat\t100\t110\t.\t-\t.\tID=end\n"
            )
            (raw / "mefinder.gff").write_text(
                "plasmid description\tmge_finder\tcomposite_transposon\t300\t400\t.\t+\t.\tName=Tn1\n"
            )
            (raw / "genomad/query_summary").mkdir(parents=True)
            (raw / "genomad/query_summary/query_virus_summary.tsv").write_text(
                "seq_name\tcoordinates\ttopology\nchr|provirus_500_700\t500-700\tProvirus\n"
            )
            (raw / "genomad/query_annotate").mkdir()
            (raw / "genomad/query_annotate/query_genes.tsv").write_text(
                "gene\tstart\tend\tvirus_hallmark\tannotation_description\tmarker\n"
                "chr_1\t520\t599\t1\tCapsid\tmarker1\n"
                "chr_2\t200\t299\t0\tOther gene\tmarker2\n"
            )
            genes = [
                dict(orf_id="IS4", contig="chr", start=151, end=250),
                dict(orf_id="too_short", contig="chr", start=152, end=251),
                dict(orf_id="transposon", contig="plasmid", start=350, end=400),
                dict(orf_id="viral", contig="chr", start=525, end=584),
                dict(orf_id="background", contig="plasmid", start=525, end=584, product="putative transposase"),
            ]
            out = root / "mobile"
            labels, manifest = annotate_mobile(source, genes, out, tool_results=raw)
            self.assertEqual(labels["IS4"]["is_transposon"], "IS (IS4)")
            self.assertEqual(labels["too_short"]["is_transposon"], "")
            self.assertEqual(labels["transposon"]["is_transposon"], "Composite transposon (Tn1)")
            self.assertEqual(labels["viral"]["phage"], "Prophage region; Viral hallmark (Capsid)")
            self.assertEqual(labels["background"], {"is_transposon": "Transposase (input annotation)", "phage": ""})
            self.assertEqual(manifest["genes_with_phage_evidence"], 1)
            with (out / "mobile_overlaps.tsv").open() as handle:
                first = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(first["fraction_cds"], "0.5")
