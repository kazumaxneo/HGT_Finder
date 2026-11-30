import tempfile
import unittest
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from gtdb_hgt.composition import composition_tracks, contig_composition
from gtdb_hgt.io import prepare_genbank, read_genes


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

    def test_circular_genbank_retains_origin_spanning_parts_for_zoom(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "query.gb"
            record = SeqRecord(Seq("AGCT" * 1000), id="ctg", annotations={"molecule_type": "DNA", "topology": "circular"})
            record.features.append(SeqFeature(CompoundLocation([SimpleLocation(3900, 4000), SimpleLocation(0, 20)]),
                                              type="CDS", qualifiers={"locus_tag": ["wrapped"], "translation": ["MK"]}))
            SeqIO.write(record, path, "genbank")
            tracks = composition_tracks(path, [dict(orf_id="wrapped", contig="ctg", start=1, end=4000)])
            self.assertTrue(tracks["contigs"]["ctg"]["circular"])
            self.assertEqual(tracks["origin_spanning"]["wrapped"], [(1, 20), (3901, 4000)])
            output = Path(directory) / "prepared"
            prepare_genbank(path, output)
            self.assertEqual(read_genes(output / "genes.tsv")[0]["origin_spanning"], "True")
