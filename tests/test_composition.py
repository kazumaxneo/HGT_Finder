import tempfile
import unittest
from pathlib import Path

from Bio.Seq import Seq

from gtdb_hgt.composition import composition_tracks, contig_composition


class CompositionTests(unittest.TestCase):
    def test_gc_uses_valid_bases_and_masks_ambiguous_windows(self):
        data = contig_composition(b"ACGTAAAANNNN", sizes=[4])
        self.assertEqual(data["length"], 12)
        self.assertEqual(data["gc"], 25)
        band = data["windows"][4]
        self.assertEqual(band["gc"], [50, 50, 25, 0, 0, None, None, None, None])
        self.assertTrue(all(x is None for x in band["delta"][5:]))
        self.assertIsNone(band["gc_band"])

    def test_reverse_complement_preserves_signature_distance(self):
        seq = Seq("AACAGATCGGGCTAAGTCAC" * 50)
        forward = contig_composition(seq, sizes=[500])["windows"][500]
        reverse = contig_composition(seq.reverse_complement(), sizes=[500])["windows"][500]
        self.assertEqual(forward["delta"], list(reversed(reverse["delta"])))
        self.assertEqual(forward["gc"], list(reversed(reverse["gc"])))

    def test_query_ids_and_coordinate_bounds(self):
        with tempfile.TemporaryDirectory() as directory:
            fasta = Path(directory) / "query.fa"
            fasta.write_text(">ctg\n" + "AGCT" * 350 + "\n", encoding="utf-8")
            data = composition_tracks(fasta, [dict(contig="ctg", end=1200)])
            self.assertEqual(data["contigs"]["ctg"]["windows"][1000]["gc"], [50, 50])
            with self.assertRaisesRegex(ValueError, "shorter"):
                composition_tracks(fasta, [dict(contig="ctg", end=1500)])
            with self.assertRaisesRegex(ValueError, "No contig IDs match"):
                composition_tracks(fasta, [dict(contig="different", end=1200)])
