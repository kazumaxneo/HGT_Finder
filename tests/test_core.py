import csv
import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from unittest.mock import patch

from gtdb_hgt.cli import main, parser, validate
from gtdb_hgt.core import (adaptive_hit_count, apply_close_rbh_orthology, apply_top_rbh_hgt, collect_hits, inheritance_call,
                           orthologous_support, score_genes, smooth_and_regions)
from gtdb_hgt.io import lineage, read_taxonomy, tax_key
from gtdb_hgt.storage import SpeciesHitStore


def tax(genus, species, family="F"):
    return lineage(f"d__Bacteria;p__P;c__C;o__O;f__{family};g__{genus};s__{genus} {species}")


def gene(i, contig="c", start=None):
    a = i * 100 if start is None else start
    return {"orf_id": f"q{i}", "contig": contig, "start": a, "end": a + 80, "gene": "", "product": ""}


class ScoringTests(unittest.TestCase):
    def setUp(self):
        self.qt = tax("A", "host")
        self.taxa = {"self": self.qt, "c1": tax("A", "a"), "c2": tax("A", "b"), "c3": tax("A", "c"),
                     "d1": tax("B", "a", "F2"), "d2": tax("B", "b", "F2"), "d3": tax("X", "a", "F3")}

    def write_hits(self, path):
        with path.open("w") as f:
            # Duplicate protein copies and multiple genomes of the same species
            # must not inflate the species vote.
            for g, sid, bits in [("self", "p", 500), ("c1", "p", 350), ("c1", "paralog", 100),
                                 ("c2", "p", 340), ("c3", "p", 330), ("d1", "p", 450),
                                 ("d2", "p", 430), ("d3", "p", 490)]:
                f.write(f"q1\t{g}::{sid}\t80\t100\t0\t0\t1\t100\t1\t100\t1e-50\t{bits}\t100\t100\n")

    def test_medians_use_species_and_supported_distal_bin(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "hits.tsv"
            self.write_hits(path)
            best, counts, _ = collect_hits(path, self.taxa, self.qt, "genus", "genus", "species")
            rows, _ = score_genes([gene(1)], best, counts, {"q1": 500}, self.taxa, self.qt)
            r = rows[0]
            self.assertEqual(r["close_hit_species"], 3)
            self.assertEqual(r["close_median_bitscore"], 340)
            self.assertEqual(r["donor_median_bitscore"], 440)
            self.assertEqual(r["donor_label"], "g__B")
            self.assertAlmostEqual(r["orf_score"], .2)
            self.assertEqual(r["top_hit_group"], "distal")
            self.assertEqual(inheritance_call(r, .15, 3), "hgt_candidate")
            self.assertTrue(r["eligible_for_window"])
            self.assertEqual(r["excluded_self"], 1)

    def test_distal_top_hit_uses_one_score_from_a_supported_taxon(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "hits.tsv"
            self.write_hits(path)
            best, counts, _ = collect_hits(path, self.taxa, self.qt, "genus", "genus", "species")
            scores, _ = score_genes([gene(1)], best, counts, {"q1": 500}, self.taxa, self.qt,
                                    score_method="adaptive", distal_score_method="top-hit")
            row = scores[0]
            self.assertEqual(row["donor_label"], "g__B")
            self.assertEqual((row["donor_scored_species"], row["donor_species"]), (1, 2))
            self.assertEqual((row["close_median_bitscore"], row["donor_score_bitscore"]), (345, 450))
            self.assertIsNone(row["donor_median_bitscore"])
            self.assertAlmostEqual(row["orf_score"], .21)

    def test_analyze_scores_only_reciprocal_hits_by_default(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            hits = root / "hits.tsv"
            self.write_hits(hits)
            (root / "tax.tsv").write_text("".join(f"{key}\t{';'.join(tax.values())}\n" for key, tax in self.taxa.items()))
            (root / "genes.tsv").write_text("orf_id\tcontig\tstart\tend\nq1\tc\t1\t90\n")
            (root / "self.tsv").write_text("q1\tq1\t100\t100\t0\t0\t1\t100\t1\t100\t0\t500\t100\t100\n")
            (root / "query.faa").write_text(">q1\nMK\n")
            refs = ("c1::p", "c2::p", "c3::p", "d1::p", "d2::p", "d3::p")
            (root / "proteins.faa").write_text("".join(f">{r}\nMK\n" for r in refs))
            args = ["analyze", "--hits", str(hits), "--genes", str(root / "genes.tsv"),
                    "--taxonomy", str(root / "tax.tsv"), "--query-genome", "self",
                    "--self-hits", str(root / "self.tsv"), "--query-faa", str(root / "query.faa"),
                    "--reference-faa", str(root / "proteins.faa")]
            with patch("gtdb_hgt.rbh.reverse_best_hits", return_value={r: "q1" for r in refs[:4]}) as reverse:
                main([*args, "--out", str(root / "out")])
            self.assertEqual(set(reverse.call_args.args[0]), set(refs))
            self.assertEqual(reverse.call_args.args[-2], .8)
            with (root / "out/orf_scores.tsv").open() as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual((row["close_hit_species"], row["distal_hit_species"]), ("3", "1"))
            self.assertEqual((row["inheritance_call"], row["hgt_support"]), ("hgt_candidate", "limited"))
            self.assertIn("sparse_distal_support", row["flags"])
            self.assertIn("hgt_single_species_top_outside_taxon", row["flags"])
            self.assertEqual(row["top_distal_taxon_species"], "1")
            with patch("gtdb_hgt.rbh.reverse_best_hits", return_value={r: "q1" for r in (*refs[:4], refs[-1])}):
                main([*args, "--out", str(root / "limited")])
            with (root / "limited/orf_scores.tsv").open() as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual((row["close_hit_species"], row["distal_hit_species"]), ("3", "2"))
            self.assertEqual((row["inheritance_call"], row["hgt_support"]), ("hgt_candidate", "limited"))
            self.assertEqual(row["orf_score"], "")
            self.assertEqual(row["eligible_for_window"], "False")
            hits.write_text(hits.read_text().replace("\t350\t", "\t455\t"))
            with patch("gtdb_hgt.rbh.reverse_best_hits", return_value={r: "q1" for r in refs[:5]}):
                main([*args, "--out", str(root / "narrow")])
            with (root / "narrow/orf_scores.tsv").open() as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertGreater(float(row["orf_score"]), 0)
            self.assertLess(float(row["orf_score"]), .15)
            self.assertEqual(row["inheritance_call"], "vertical_compatible")
            self.assertIn("orthology_narrow_margin", row["flags"].split(";"))

    def test_narrow_close_rbh_still_requires_a_positive_lead_and_alignment_quality(self):
        source = dict(inheritance_call="unresolved", top_hit_group="close", self_bitscore=275,
                      min_hit_quality=.5, flags="rbh_50pct_fallback", orf_score=.003636)
        full = dict(bitscore=265, pident=95.3, qcov=1., scov=.992)
        partial = dict(full, qcov=.6, scov=.5)
        for hit, outside, fallback, expected in (
                (full, 261, False, "orthology_narrow_margin"),
                (full, 265, False, ""),
                (partial, 261, False, ""),
                (partial, 261, True, "orthology_low_coverage;orthology_narrow_margin"),
                (dict(partial, pident=79.9), 261, True, "")):
            with self.subTest(hit=hit, outside=outside, fallback=fallback):
                row = dict(source, flags=source["flags"] if fallback else "")
                apply_close_rbh_orthology(row, [hit], outside, coverage_fallback=fallback)
                self.assertEqual(row["inheritance_call"], "vertical_compatible" if expected else "unresolved")
                self.assertEqual(row["orf_score"], source["orf_score"])
                self.assertEqual(row["flags"].removeprefix("rbh_50pct_fallback").lstrip(";"), expected)

    def test_limited_hgt_accepts_a_single_outside_top_or_tie(self):
        for group, label, note in (("distal", "hgt_candidate", "hgt_outside_top_rbh"),
                                   ("tied", "hgt_candidate", "hgt_cross_group_top_tie"),
                                   ("close", "unresolved", None), ("", "unresolved", None)):
            with self.subTest(group=group):
                row = dict(inheritance_call="unresolved", hgt_support="", top_hit_group=group,
                           top_distal_taxon_species=1, flags="rbh_50pct_fallback", orf_score=None)
                apply_top_rbh_hgt(row, ())
                self.assertEqual(row["inheritance_call"], label)
                self.assertIsNone(row["orf_score"])
                if note:
                    self.assertEqual(row["hgt_support"], "limited")
                    self.assertEqual(row["flags"].split(";"),
                                     ["rbh_50pct_fallback", note, "hgt_single_species_top_outside_taxon"])
                else:
                    self.assertEqual(row["flags"], "rbh_50pct_fallback")

    def test_cross_group_bit_score_tie_is_explicit(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "hits.tsv"
            self.write_hits(path)
            best, counts, _ = collect_hits(path, self.taxa, self.qt, "genus", "genus", "species")
            best["q1"][tax_key(self.taxa["c1"], "species")]["bitscore"] = 490
            rows, _ = score_genes([gene(1)], best, counts, {"q1": 500}, self.taxa, self.qt)
            self.assertEqual(rows[0]["top_hit_group"], "tied")
            self.assertEqual(rows[0]["top_distal_taxon_species"], 1)
            row = dict(rows[0], inheritance_call=inheritance_call(rows[0], .5, 3))
            apply_top_rbh_hgt(row, best["q1"].values())
            self.assertEqual(row["hgt_support"], "limited")
            self.assertIn("hgt_cross_group_top_tie", row["flags"].split(";"))

    def test_short_protein_stays_unknown_when_top_genera_are_near_identical(self):
        hits = [dict(tax=tax(f"Genus{i}", "a"), bitscore=90, pident=98, qcov=1, scov=.95)
                for i in range(12)]
        hits.extend(dict(hit, tax=tax(f"Distant{i}", "a"), bitscore=50, pident=60)
                    for i, hit in enumerate(hits[:6]))
        base = dict(inheritance_call="unresolved", hgt_support="", top_hit_group="tied",
                    top_distal_taxon_species=3, flags="", protein_length=45)
        row = dict(base)
        apply_top_rbh_hgt(row, hits)
        self.assertEqual(row["inheritance_call"], "unresolved")
        self.assertFalse(row["hgt_support"])
        self.assertEqual(row["flags"], "broadly_conserved_short_rbh")

        # Three failed alignments at the cutoff count against the 80% requirement.
        contested = [dict(hit, scov=.89) if i in (9, 10, 11) else hit for i, hit in enumerate(hits)]
        examples = [(base, contested), (base, hits[:4] * 3), (dict(base, protein_length=81), hits)]
        for source, references in examples:
            row = dict(source)
            apply_top_rbh_hgt(row, references)
            self.assertEqual((row["inheritance_call"], row["hgt_support"]), ("hgt_candidate", "limited"))

        row = dict(base, inheritance_call="hgt_candidate")
        apply_top_rbh_hgt(row, hits)
        self.assertEqual((row["inheritance_call"], row["flags"]), ("hgt_candidate", ""))

    def test_fallback_only_retries_orfs_with_no_primary_rbh(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            hits = root / "hits.tsv"
            input_hits = [
                ("q1", "c1::p1", 90, 360), ("q1", "c2::p1", 75, 370),
                ("q2", "c1::p2", 90, 330), ("q2", "c2::p2", 65, 340),
                ("q2", "c3::p2", 65, 335), ("q2", "d1::p2", 65, 280),
                ("q3", "c1::p3", 65, 200), ("q3", "d1::p3", 65, 285),
            ]
            hits.write_text("".join(f"{q}\t{s}\t100\t{end}\t0\t0\t1\t{end}\t1\t{end}\t1e-6\t{bits}\t100\t100\n"
                                    for q, s, end, bits in input_hits))
            (root / "tax.tsv").write_text("".join(f"{key}\t{';'.join(tax.values())}\n" for key, tax in self.taxa.items()))
            (root / "genes.tsv").write_text("orf_id\tcontig\tstart\tend\nq1\tc\t1\t90\nq2\tc\t120\t210\nq3\tc\t240\t330\n")
            (root / "self.tsv").write_text("".join(f"{q}\t{q}\t100\t100\t0\t0\t1\t100\t1\t100\t0\t500\t100\t100\n"
                                                 for q in ("q1", "q2", "q3")))
            (root / "query.faa").write_text(">q1\nMK\n>q2\nMK\n>q3\nMK\n")
            (root / "proteins.faa").write_text("".join(f">{s}\nMK\n" for _, s, _, _ in input_hits))
            args = ["analyze", "--hits", str(hits), "--genes", str(root / "genes.tsv"),
                    "--self-hits", str(root / "self.tsv"), "--taxonomy", str(root / "tax.tsv"),
                    "--query-genome", "self", "--query-faa", str(root / "query.faa"),
                    "--reference-faa", str(root / "proteins.faa")]

            def reverse(proteins, _query, _scratch, _out, _diamond, _jobs, coverage, evalue):
                self.assertEqual(evalue, 1e-5)
                if coverage == .8:
                    self.assertEqual(set(proteins), {"c1::p1", "c1::p2"})
                    return {"c1::p1": "q1"}
                self.assertEqual(coverage, .5)
                self.assertTrue(all(p.endswith(("::p2", "::p3")) for p in proteins))
                return {p: "q" + p[-1] for p in proteins}

            with patch("gtdb_hgt.rbh.reverse_best_hits", side_effect=reverse) as calls:
                main([*args, "--out", str(root / "out")])
                main([*args, "--out", str(root / "strict"), "--no-rbh-coverage-fallback"])
            self.assertEqual(calls.call_count, 3)
            for directory, called in (("out", True), ("strict", False)):
                with (root / directory / "orf_scores.tsv").open() as handle:
                    q1, q2, q3 = list(csv.DictReader(handle, delimiter="\t"))
                self.assertNotIn("rbh_50pct_fallback", q1["flags"])
                self.assertEqual(q1["close_hit_species"], "1")
                self.assertEqual("rbh_50pct_fallback" in q2["flags"], called)
                self.assertEqual(q2["inheritance_call"], "vertical_compatible" if called else "unresolved")
                self.assertEqual("orthology_low_coverage" in q2["flags"], called)
                self.assertEqual(q2["orthologous_support"], "best_close_hit" if called else "")
                self.assertEqual(q2["orf_score"], "")
                self.assertEqual(q2["eligible_for_window"], "False")
                self.assertEqual(q3["inheritance_call"], "hgt_candidate" if called else "unresolved")
                self.assertEqual(q3["hgt_support"], "limited" if called else "")
                self.assertEqual("hgt_single_species_top_outside_taxon" in q3["flags"], called)
                self.assertEqual(q3["orf_score"], "")

    def test_partial_orthology_compares_only_the_best_close_hit(self):
        first = dict(bitscore=424, qcov=.506, scov=.5, pident=94.)
        second = dict(bitscore=340, qcov=.504, scov=.505, pident=75.)
        self.assertEqual(orthologous_support([first, second], 354, "close", 456, .5), "")
        self.assertEqual(orthologous_support([first, second], 354, "close", 456, .5, low_coverage=True),
                         "best_close_hit")
        self.assertEqual(orthologous_support([first], 354, "close", 456, .5, low_coverage=True),
                         "best_close_hit")
        for strongest, best_outside, top in ((dict(first, pident=79.), 354, "close"),
                                            (dict(first, scov=.49), 354, "close"),
                                            (first, 417, "close"), (first, 424, "tied")):
            with self.subTest(strongest=strongest, best_outside=best_outside, top=top):
                self.assertEqual(orthologous_support([strongest, second], best_outside, top, 456, .5,
                                                     low_coverage=True), "")

    def test_sparse_distal_hits_can_support_an_orthologous_call(self):
        close = tax_key(self.qt, "genus")
        distal = tax_key(self.taxa["d1"], "genus")
        other = tax_key(self.taxa["d3"], "genus")
        for scores, expected in (([], "vertical_compatible"), ([344], "vertical_compatible"),
                                 ([345], "vertical_compatible"), ([344, 349], "unresolved"),
                                 ([475], "unresolved"), ([350], "unresolved")):
            with self.subTest(distal_scores=scores):
                hits = [dict(group="close", donor_key=close, bitscore=bits) for bits in (350, 340, 330)]
                hits.extend(dict(group="distal", donor_key=key, bitscore=bits)
                            for key, bits in zip((distal, other), scores))
                rows, _ = score_genes([gene(1)], {"q1": dict(enumerate(hits))}, defaultdict(Counter),
                                      {"q1": 500}, self.taxa, self.qt,
                                      score_method="adaptive", distal_score_method="top-hit")
                row = rows[0]
                self.assertEqual(inheritance_call(row, .15, 3), expected)
                if scores:
                    self.assertFalse(row["eligible_for_window"])
                if scores and expected == "vertical_compatible":
                    self.assertEqual(row["donor_normalized_bitscore"], max(scores) / 500)
                    self.assertIn("sparse_distal_support", row["flags"])

    def test_adaptive_medians_keep_weak_close_hits_out_of_baseline(self):
        self.assertEqual([adaptive_hit_count(n) for n in (0, 1, 2, 3, 10, 25, 77, 100)],
                         [0, 0, 2, 2, 5, 5, 9, 10])
        best = defaultdict(dict)
        close = tax_key(self.qt, "genus")
        donor = tax_key(self.taxa["d1"], "genus")
        for group, taxon, bitscores in (
                ("close", close, [495, 485, 435, 320, 300, 290, 250, 200, 190]),
                ("distal", donor, [420, 410, 400]),
                ("distal", tax_key(self.taxa["d3"], "genus"), [480])):
            for bits in bitscores:
                best["q1"][bits] = dict(group=group, donor_key=taxon, bitscore=bits)
        args = ([gene(1)], best, defaultdict(Counter), {"q1": 500}, self.taxa, self.qt)
        legacy, _ = score_genes(*args)
        adaptive, summaries = score_genes(*args, score_method="adaptive")
        row = adaptive[0]
        self.assertEqual(inheritance_call(legacy[0], .15, 3), "hgt_candidate")
        self.assertEqual(inheritance_call(row, .15, 3), "vertical_compatible")
        self.assertEqual((row["close_scored_species"], row["close_hit_species"]), (5, 9))
        self.assertEqual((row["donor_scored_species"], row["donor_species"]), (2, 3))
        self.assertEqual(row["close_median_bitscore"], 435)
        self.assertEqual(row["donor_median_bitscore"], 415)
        self.assertEqual(next(s for s in summaries if s["group"] == "close")["median_bitscore"], 300)

    def test_orf_prediction_keeps_ambiguous_evidence_unresolved(self):
        good = dict(orf_score=-.2, close_hit_species=3, eligible_for_window=True, top_hit_group="close")
        self.assertEqual(inheritance_call(good, .15, 3), "vertical_compatible")
        self.assertEqual(inheritance_call(dict(good, orf_score=.15), .15, 3), "hgt_candidate")
        for changes in (dict(orf_score=.04), dict(top_hit_group="distal"), dict(top_hit_group="tied"),
                        dict(eligible_for_window=False), dict(orf_score=None), dict(orf_score=.9, close_hit_species=0)):
            with self.subTest(changes=changes):
                self.assertEqual(inheritance_call({**good, **changes}, .15, 3), "unresolved")

    def test_best_close_hit_can_support_orthology_without_hgt_support(self):
        close = dict(bitscore=450, qcov=1, scov=1, pident=95)
        far = dict(bitscore=400, qcov=1, scov=1, pident=85)
        for near, outside, top_group, expected in (
                ([close], None, "close", "best_close_hit"),
                ([close], 400, "close", "best_close_hit"),
                ([close], 440, "close", ""),
                ([close], 450, "tied", ""),
                ([dict(close, pident=30)], None, "close", ""),
                ([close, far], 420, "close", "best_close_hit"),
                ([close, far], 380, "close", "best_close_hit")):
            with self.subTest(near=near, outside=outside):
                self.assertEqual(orthologous_support(near, outside, top_group, 500, .5), expected)
        sparse = dict(close_hit_species=1, eligible_for_orf_call=False, orf_score=None)
        for support in ("best_close_hit", "single_close_hit", "two_close_hits"):
            self.assertEqual(inheritance_call(dict(sparse, orthologous_support=support), .15, 3), "vertical_compatible")
        scored = dict(close_hit_species=3, eligible_for_orf_call=True, orf_score=.20,
                      orthologous_support="best_close_hit")
        self.assertEqual(inheritance_call(scored, .15, 3), "hgt_candidate")

    def test_disk_and_memory_aggregation_agree(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "hits.tsv"
            self.write_hits(path)
            best, counts, _ = collect_hits(path, self.taxa, self.qt, "genus", "genus", "species")
            expected, _ = score_genes([gene(1)], best, counts, {"q1": 500}, self.taxa, self.qt)
            store = SpeciesHitStore(Path(d) / "store.sqlite", self.taxa, "genus", "genus", self.qt)
            try:
                b, c, _ = collect_hits(path, self.taxa, self.qt, "genus", "genus", "species", disk_store=store)
                actual, _ = score_genes([gene(1)], b, c, {"q1": 500}, self.taxa, self.qt)
                self.assertEqual(actual, expected)
            finally:
                store.close()

    def test_close_absence_explicit_policy_and_no_hit_na(self):
        hits = defaultdict(dict)
        for g in ["d1", "d2"]:
            t = self.taxa[g]
            hits["q1"][tax_key(t, "species")] = {"bitscore": 450, "group": "distal", "donor_key": tax_key(t, "genus")}
        counts = defaultdict(Counter)
        rows, _ = score_genes([gene(1), gene(2)], hits, counts, {"q1": 500, "q2": 500}, self.taxa, self.qt)
        self.assertAlmostEqual(rows[0]["orf_score"], .9)
        self.assertIn("close_not_detected_above_filters", rows[0]["flags"])
        self.assertIsNone(rows[1]["orf_score"])
        self.assertFalse(rows[1]["eligible_for_window"])
        rows, _ = score_genes([gene(1)], hits, counts, {"q1": 500}, self.taxa, self.qt, missing_close="na")
        self.assertIsNone(rows[0]["orf_score"])

    def test_family_boundary_changes_group(self):
        # Same family, different genus: distal under genus; close under family.
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "hits.tsv"
            t = {"b": tax("B", "b")}
            path.write_text("q1\tb::p\t80\t100\t0\t0\t1\t100\t1\t100\t1e-30\t400\t100\t100\n")
            b, _, _ = collect_hits(path, t, self.qt, "genus", "genus", "species")
            self.assertEqual(next(iter(b["q1"].values()))["group"], "distal")
            b, _, _ = collect_hits(path, t, self.qt, "family", "genus", "species")
            self.assertEqual(next(iter(b["q1"].values()))["group"], "close")

    def test_accession_prefix_and_taxonomy_headers(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "tax.tsv"
            p.write_text("accession\tgtdb_taxonomy\nRS_GCF_000001.1\td__Bacteria;p__P;c__C;o__O;f__F;g__A;s__A x\n")
            self.assertIn("GCF_000001.1", read_taxonomy(p))


class WindowTests(unittest.TestCase):
    def row(self, i, score, contig="c", start=None):
        return {**gene(i, contig, start), "orf_score": score, "eligible_for_window": score is not None,
                "donor_taxon": "g__B", "flags": ""}

    def test_window_not_cross_contig_or_gap_and_na_not_zero(self):
        rows = [self.row(1, .5), self.row(2, None), self.row(3, .4), self.row(4, .3),
                self.row(5, .9, start=50000), self.row(6, .9, "different")]
        out, _ = smooth_and_regions(rows, window=5, min_valid=3)
        first = next(r for r in out if r["orf_id"] == "q2")
        self.assertAlmostEqual(first["window_score"], .4)
        self.assertEqual(first["window_valid_orfs"], 3)
        for orf in ["q5", "q6"]:
            self.assertIsNone(next(r for r in out if r["orf_id"] == orf)["window_score"])

    def test_isolated_positive_not_region_and_consecutive_signal_is(self):
        values = [-.4, -.3, .5, -.35, -.25]
        rows, regions = smooth_and_regions([self.row(i+1, v) for i,v in enumerate(values)])
        self.assertAlmostEqual(rows[2]["window_score"], -.16)
        self.assertEqual(regions, [])
        rows, regions = smooth_and_regions([self.row(i+1, v) for i,v in enumerate([.5,.4,.02,.45,.35])])
        self.assertAlmostEqual(rows[2]["window_score"], .344)
        self.assertEqual(len(regions), 1)
        self.assertEqual(regions[0]["n_orfs"], 5)

    def test_invalid_window_rejected(self):
        with self.assertRaises(ValueError):
            smooth_and_regions([], window=4)

    def test_origin_spanning_orf_does_not_enter_linear_windows(self):
        origin = self.row(1, -.2, start=1)
        origin.update(end=4000, close_hit_species=4, top_hit_group="close")
        next_gene = self.row(2, .1)
        scores, regions = smooth_and_regions([origin, next_gene], window=3, min_valid=1,
                                             origin_spanning_orfs={"q1"})
        self.assertFalse(scores[0]["eligible_for_window"])
        self.assertIsNone(scores[0]["window_score"])
        self.assertEqual(inheritance_call(scores[0], .15, 3), "vertical_compatible")
        self.assertEqual(inheritance_call(dict(scores[0], eligible_for_orf_call=False), .15, 3), "unresolved")
        self.assertEqual(next_gene["window_score"], .1)
        self.assertEqual(next_gene["window_orfs"], 1)
        self.assertEqual(regions, [])


class DefaultTests(unittest.TestCase):
    def test_user_defaults(self):
        a = parser().parse_args(["run", "--genbank", "x.gbk", "--db", "db.dmnd", "--taxonomy", "tax.tsv",
                                 "--query-genome", "GCA_1.1", "--out", "run"])
        validate(a)
        self.assertEqual(a.close_rank, "genus")
        self.assertEqual(a.score_method, "adaptive")
        self.assertEqual(a.hit_mode, "rbh")
        self.assertEqual(a.distal_score, "top-hit")
        self.assertEqual((a.min_query_cover, a.min_subject_cover), (.8, .8))
        self.assertEqual(a.window, 5)
        self.assertEqual(a.max_target_seqs, 0)

    def test_legacy_method_and_explicit_coverage(self):
        a = parser().parse_args(["analyze", "--hits", "hits.tsv", "--self-hits", "self.tsv",
                                 "--genes", "genes.tsv", "--taxonomy", "tax.tsv", "--query-genome", "GCA_1.1",
                                 "--out", "run", "--hit-mode", "forward", "--score-method", "all-hits", "--min-query-cover", "0.7"])
        validate(a)
        self.assertEqual((a.min_query_cover, a.min_subject_cover), (.7, .5))


if __name__ == "__main__":
    unittest.main()
