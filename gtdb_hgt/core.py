"""Provisional, interpretable similarity scores; never HGT probabilities."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from heapq import nlargest
import math
from pathlib import Path
from statistics import median

from .io import BLAST_COLUMNS, DEFAULT_EVALUE, canonical_accession, open_text, tax_key
from .quality import alignment_quality, best_bit_hit, hit_quality


def blast_rows(path: Path, query_ids=None):
    with open_text(path) as f:
        for line_no, line in enumerate(f, 1):
            if not line.strip() or line.startswith("#"):
                continue
            if query_ids is not None and line.split("\t", 1)[0] not in query_ids:
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] == "qseqid":
                continue
            if len(parts) != len(BLAST_COLUMNS):
                raise ValueError(f"{path}:{line_no}: expected 14 DIAMOND columns, found {len(parts)}")
            row = dict(zip(BLAST_COLUMNS, parts))
            for key in ("bitscore", "evalue", "pident"):
                row[key] = float(row[key])
                if not math.isfinite(row[key]) or row[key] < 0:
                    raise ValueError(f"Invalid {key} at {path}:{line_no}")
            for key in ("qlen", "slen", "qstart", "qend", "sstart", "send"):
                row[key] = int(row[key])
            if row["qlen"] <= 0 or row["slen"] <= 0:
                raise ValueError(f"Invalid sequence length at {path}:{line_no}")
            row["qcov"] = (abs(row["qend"] - row["qstart"]) + 1) / row["qlen"]
            row["scov"] = (abs(row["send"] - row["sstart"]) + 1) / row["slen"]
            yield row


def self_scores(path: Path) -> dict[str, float]:
    result = {}
    for r in blast_rows(path):
        if r["qseqid"] == r["sseqid"]:
            result[r["qseqid"]] = max(result.get(r["qseqid"], 0), r["bitscore"])
    if not result:
        raise ValueError("No exact query-ID self alignments in self-hits file")
    return result


def collect_hits(path, taxa, query_tax, close_rank, donor_rank, exclude_rank,
                 query_genome=None, subject_map=None, evalue=DEFAULT_EVALUE,
                 min_query_cover=0.5, min_subject_cover=0.5, disk_store=None, *, query_ids=None):
    """All eligible hits, collapsed to the best protein per GTDB species.

    Reference taxonomies must cover actual genomes in the search DB. No hit cap
    is imposed here. Retaining one species vote prevents copy/strain inflation.
    Memory scales with distinct query/species pairs, not raw protein hit rows.
    """
    subject_map = subject_map or {}
    close_key = tax_key(query_tax, close_rank)
    if close_key is None:
        raise ValueError(f"Query taxonomy is incomplete at {close_rank}")
    exclude_key = tax_key(query_tax, exclude_rank) if exclude_rank != "none" else None
    if exclude_rank != "none" and exclude_key is None:
        raise ValueError(f"Query taxonomy is incomplete at self-exclude rank {exclude_rank}")
    best = disk_store if disk_store is not None else defaultdict(dict)
    counts = defaultdict(Counter)
    audit = Counter()
    query_genome = canonical_accession(query_genome) if query_genome else None
    for row in blast_rows(path, query_ids):
        q, sid = row["qseqid"], row["sseqid"]
        counts[q]["raw_hits"] += 1
        audit["raw_hits"] += 1
        if row["evalue"] > evalue or row["qcov"] < min_query_cover or row["scov"] < min_subject_cover:
            counts[q]["filtered_alignment"] += 1
            continue
        genome = subject_map.get(sid)
        if genome is None:
            genome = canonical_accession(sid.split("::", 1)[0]) if "::" in sid else None
        if genome is None or genome not in taxa:
            counts[q]["unknown_taxonomy"] += 1
            audit["unknown_taxonomy"] += 1
            continue
        tax = taxa[genome]
        if genome == query_genome or (exclude_key is not None and tax_key(tax, exclude_rank) == exclude_key):
            counts[q]["excluded_self"] += 1
            continue
        species = tax_key(tax, "species")
        donor = tax_key(tax, donor_rank)
        ref_close = tax_key(tax, close_rank)
        if species is None or donor is None or ref_close is None:
            counts[q]["incomplete_taxonomy"] += 1
            continue
        if row["bitscore"] <= 0:
            continue
        # Validate the quality inputs, but do not filter away comparison hits.
        alignment_quality(row["pident"], row["qcov"], row["scov"])
        counts[q]["eligible_protein_hits"] += 1
        row = {**row, "genome_id": genome, "tax": tax,
               "group": "close" if ref_close == close_key else "distal", "donor_key": donor}
        if disk_store is not None:
            disk_store.put(q, species, row)
        else:
            old = best[q].get(species)
            if old is None or (row["bitscore"], row["qcov"], row["scov"], sid) > (old["bitscore"], old["qcov"], old["scov"], old["sseqid"]):
                best[q][species] = row
    if disk_store is not None:
        disk_store.flush()
    return best, counts, dict(audit)


SCORE_DEFINITIONS = {
    "adaptive": "best-supported distal taxon upper-hit median minus close upper-hit median, both of self-normalized bit scores",
    "all-hits": "best-supported distal taxon species median minus close species median, both of self-normalized bit scores",
}
DISTAL_SCORE_METHODS = ("top-hit", "median")
ORTHOLOGOUS_MARGIN = 0.02
ORTHOLOGOUS_FALLBACK_MIN_IDENTITY = 80.0
SHORT_RBH_CONSERVATION = dict(max_length_aa=80, min_identity=97.0, min_coverage=0.9,
                              top_genera=10, min_conserved_genera=5, min_conserved_fraction=0.8)


def score_definition(score_method, distal_score_method):
    if distal_score_method == "median":
        return SCORE_DEFINITIONS[score_method]
    close = "close upper-hit median" if score_method == "adaptive" else "close species median"
    return f"highest self-normalized bit score across supported distal taxa minus self-normalized {close}"


def normalize_bitscore(bitscore, self_bitscore):
    """Scale a hit by the self alignment of its query protein."""
    return bitscore / self_bitscore if bitscore is not None and self_bitscore and self_bitscore > 0 else None


def adaptive_hit_count(species_count):
    """Use about half of small groups and a decreasing fraction of large ones."""
    if species_count < 2:
        return 0
    half = (species_count + 1) // 2
    upper_limit = max(5, 1 + math.isqrt(species_count - 1))
    return max(2, min(half, upper_limit))


def orthologous_support(close_hits, best_distal, top_group, self_bitscore, min_hit_quality, *,
                        low_coverage=False, allow_narrow_margin=False):
    """Use the strongest close hit as additional support for a vertical call."""
    if top_group != "close" or not close_hits or not self_bitscore or self_bitscore <= 0:
        return ""
    top = best_bit_hit(close_hits)
    if low_coverage:
        if ((top.get("pident") or 0) < ORTHOLOGOUS_FALLBACK_MIN_IDENTITY or
                min(top.get("qcov") or 0, top.get("scov") or 0) < .5):
            return ""
    elif min_hit_quality:
        quality = hit_quality(top)
        if quality is None or quality < min_hit_quality:
            return ""
    if best_distal is not None:
        margin = (top["bitscore"] - best_distal) / self_bitscore
        if margin <= 0:
            return ""
        if margin <= ORTHOLOGOUS_MARGIN:
            return "best_close_hit_narrow_margin" if allow_narrow_margin else ""
    return "best_close_hit"


def score_genes(genes, best, counts, selfs, taxa, query_tax, close_rank="genus",
                donor_rank="genus", exclude_rank="species", query_genome=None,
                min_close_genomes=3, min_donor_species=2, missing_close="zero", min_hit_quality=0,
                *, score_method="all-hits", distal_score_method="median"):
    if not math.isfinite(min_hit_quality) or not 0 <= min_hit_quality <= 1:
        raise ValueError("min-hit-quality must be between 0 and 1")
    if score_method not in SCORE_DEFINITIONS:
        raise ValueError(f"Unknown score method: {score_method}")
    if distal_score_method not in DISTAL_SCORE_METHODS:
        raise ValueError(f"Unknown distal score method: {distal_score_method}")
    adaptive = score_method == "adaptive"
    distal_top_hit = distal_score_method == "top-hit"
    if adaptive:
        min_donor_species = max(2, min_donor_species)
    close_key = tax_key(query_tax, close_rank)
    excluded = tax_key(query_tax, exclude_rank) if exclude_rank != "none" else None
    query_genome = canonical_accession(query_genome) if query_genome else None
    close_genomes = [g for g, t in taxa.items() if tax_key(t, close_rank) == close_key
                     and g != query_genome and (excluded is None or tax_key(t, exclude_rank) != excluded)]
    # Reference availability is distinct species, not copies of one strain.
    close_species_available = len({tax_key(taxa[g], "species") for g in close_genomes if tax_key(taxa[g], "species")})
    scored, summaries = [], []
    for gene in genes:
        q = gene["orf_id"]
        normalizer = selfs.get(q)
        hits = list(best.get(q, {}).values())
        c = [h for h in hits if h["group"] == "close"]
        d = defaultdict(list)
        for h in hits:
            if h["group"] == "distal":
                d[h["donor_key"]].append(h)
        group_scores = {}
        best_distal = None
        top_distal_taxon_species = 0
        for group, group_hits in d.items():
            values = [h["bitscore"] for h in group_hits]
            all_median = median(values)
            highest = max(values)
            if best_distal is None or highest > best_distal:
                best_distal = highest
                top_distal_taxon_species = len(values)
            elif highest == best_distal:
                top_distal_taxon_species = max(top_distal_taxon_species, len(values))
            if distal_top_hit:
                n_used = int(len(values) >= min_donor_species)
                group_scores[group] = (highest, n_used)
            else:
                n_used = adaptive_hit_count(len(values)) if adaptive else len(values)
                group_scores[group] = (median(nlargest(n_used, values)) if adaptive and n_used else all_median, n_used)
            summaries.append({"orf_id": q, "group": "distal", "taxon": ";".join(group),
                              "species_count": len(values), "median_bitscore": all_median,
                              "min_bitscore": min(values), "max_bitscore": highest})
        close_used = adaptive_hit_count(len(c)) if adaptive else len(c)
        cb = None
        best_close = None
        if c:
            values = [h["bitscore"] for h in c]
            all_median = median(values)
            best_close = max(values)
            if close_used:
                cb = median(nlargest(close_used, values)) if adaptive else all_median
            summaries.append({"orf_id": q, "group": "close", "taxon": ";".join(close_key),
                              "species_count": len(values), "median_bitscore": all_median,
                              "min_bitscore": min(values), "max_bitscore": best_close})
        # Keep the best unsupported bin visible for auditing sparse references.
        supported = [key for key in d if len(d[key]) >= min_donor_species]
        def donor_order(key):
            raw = group_scores[key][0]
            scaled = normalize_bitscore(raw, normalizer)
            return (scaled if scaled is not None else raw, raw, len(d[key]), key)

        top = best_bit_hit(hits)
        top_group = top["group"] if top else ""
        if top and any(hit["group"] != top_group and hit["bitscore"] == top["bitscore"] for hit in hits):
            top_group = "tied"
        sparse_distal = bool(d and not supported)
        strongest_distal = best_bit_hit([h for group_hits in d.values() for h in group_hits]) if sparse_distal else None
        vertical_only = (strongest_distal is not None and cb is not None and len(c) >= min_close_genomes
                         and top_group == "close" and strongest_distal["bitscore"] <= cb)
        donor = strongest_distal["donor_key"] if vertical_only else max(supported or d, key=donor_order, default=None)
        dh = d[donor] if donor else []
        top_quality = hit_quality(top)
        donor_quality = hit_quality(best_bit_hit(dh))
        distal_bitscore, donor_used = group_scores.get(donor, (None, 0))
        if vertical_only:
            distal_bitscore, donor_used = strongest_distal["bitscore"], 1
        elif not donor_used:
            distal_bitscore = None
        close_normalized = normalize_bitscore(cb, normalizer)
        distal_normalized = normalize_bitscore(distal_bitscore, normalizer)
        flags = []
        eligible = True
        if not normalizer or normalizer <= 0:
            flags.append("missing_self_score")
            eligible = False
        if close_species_available < min_close_genomes:
            flags.append("insufficient_close_reference_species")
            eligible = False
        if not dh:
            flags.append("no_distal_hit")
        elif sparse_distal:
            flags.append("sparse_distal_support")
            eligible = eligible and vertical_only
        if adaptive and c and not close_used:
            flags.append("sparse_close_support")
            eligible = False
        elif cb is None:
            flags.append("close_not_detected_above_filters")
            if missing_close == "na":
                eligible = False
        if not hits:
            flags.append("no_usable_hit")
            eligible = False
        if counts[q]["unknown_taxonomy"]:
            flags.append("some_hits_unmapped_taxonomy")
        # Distal absence is a valid non-positive comparison when close hits
        # exist. Neither side observed is always NA. Missing close zero is an
        # explicit censoring convention, never evidence of biological absence.
        score = None
        comparable = not (adaptive and c and not close_used) and not (
            (adaptive or distal_top_hit) and sparse_distal and not vertical_only
        )
        if normalizer and normalizer > 0 and hits and comparable and (cb is not None or missing_close == "zero"):
            # Both sides have the same divisor. Subtract the numerators first
            # to avoid rounding twice at the decision threshold.
            score = ((distal_bitscore or 0.0) - (cb or 0.0)) / normalizer
            if abs(score) > 1:
                flags.append("normalized_score_outside_unit_range")
        raw_score = score
        quality_status = "no_usable_hit" if not hits else "not_applied"
        if hits and min_hit_quality > 0:
            quality_status = "pass"
            if top_quality is None:
                quality_status = "unavailable"
                flags.append("missing_top_hit_quality")
            elif top_quality < min_hit_quality:
                quality_status = "low_top_hit_quality"
                flags.append(quality_status)
            elif score is not None and score > 0:
                if donor_quality is None:
                    quality_status = "unavailable"
                    flags.append("missing_donor_hit_quality")
                elif donor_quality < min_hit_quality:
                    quality_status = "low_donor_hit_quality"
                    flags.append(quality_status)
            if quality_status != "pass":
                score = None
                eligible = False
        scored.append({**gene, "self_bitscore": normalizer, "close_rank": close_rank,
                       "donor_rank": donor_rank, "close_reference_species": close_species_available,
                       "close_hit_species": len(c), "distal_hit_species": sum(len(h) for h in d.values()),
                       "top_distal_taxon_species": top_distal_taxon_species,
                       "close_scored_species": close_used, "donor_scored_species": donor_used,
                       "close_median_bitscore": cb, "donor_score_bitscore": distal_bitscore,
                       "close_normalized_bitscore": close_normalized, "donor_normalized_bitscore": distal_normalized,
                       "best_close_normalized_bitscore": normalize_bitscore(best_close, normalizer),
                       "top_hit_normalized_bitscore": normalize_bitscore(top["bitscore"], normalizer) if top else None,
                       "donor_median_bitscore": None if distal_top_hit or vertical_only else distal_bitscore,
                       "donor_species": len(dh), "donor_taxon": ";".join(donor) if donor else "",
                       "donor_label": donor[-1] if donor else "", "raw_orf_score": raw_score, "orf_score": score,
                       "top_hit_subject": top.get("sseqid", "") if top else "",
                       "top_hit_pident": top.get("pident") if top else None,
                       "top_hit_qcov": top.get("qcov") if top else None,
                       "top_hit_scov": top.get("scov") if top else None,
                       "top_hit_evalue": top.get("evalue") if top else None,
                       "top_hit_quality": top_quality, "donor_top_hit_quality": donor_quality,
                       "orthologous_support": orthologous_support(c, best_distal, top_group, normalizer, min_hit_quality),
                       "min_hit_quality": min_hit_quality, "quality_status": quality_status,
                       "eligible_for_orf_call": eligible, "eligible_for_window": eligible and not sparse_distal,
                       "flags": ";".join(flags), "top_hit_group": top_group,
                       **{key: counts[q][key] for key in ("raw_hits", "eligible_protein_hits", "filtered_alignment", "unknown_taxonomy", "excluded_self")}})
    return scored, summaries


def inheritance_call(row, threshold, min_close_species):
    """Give an ORF-level screening label from the existing similarity evidence."""
    score = row.get("orf_score")
    close_hits = row.get("close_hit_species") or 0
    eligible = row.get("eligible_for_orf_call", row.get("eligible_for_window"))
    if score is not None and eligible and close_hits >= min_close_species:
        if score > 0 and score >= threshold:
            return "hgt_candidate"
        if score <= 0 and row.get("top_hit_group") == "close":
            return "vertical_compatible"
    if row.get("orthologous_support") in ("best_close_hit", "best_close_hit_narrow_margin",
                                          "single_close_hit", "two_close_hits"):
        return "vertical_compatible"
    if row.get("hgt_support") == "limited":
        return "hgt_candidate"
    return "unresolved"


def apply_close_rbh_orthology(row, close_hits, best_distal, *, coverage_fallback=False):
    """Resolve a close top RBH after the standard ORF decision remains inconclusive."""
    if row["inheritance_call"] != "unresolved":
        return
    args = close_hits, best_distal, row["top_hit_group"], row["self_bitscore"], row["min_hit_quality"]
    support = orthologous_support(*args, allow_narrow_margin=True)
    flags = [row["flags"]]
    if not support and coverage_fallback:
        support = orthologous_support(*args, low_coverage=True, allow_narrow_margin=True)
        if support:
            flags.append("orthology_low_coverage")
    if support:
        if support == "best_close_hit_narrow_margin":
            flags.append("orthology_narrow_margin")
        row.update(inheritance_call="vertical_compatible", orthologous_support=support,
                   flags=";".join(filter(None, flags)))


def broadly_conserved_short_rbh(protein_length, hits):
    """Check whether the strongest genus representatives can distinguish lineages."""
    rule = SHORT_RBH_CONSERVATION
    if not 0 < protein_length <= rule["max_length_aa"]:
        return False
    by_genus = defaultdict(list)
    for hit in hits:
        genus = tax_key(hit["tax"], "genus")
        if genus:
            by_genus[genus].append(hit)
    if len(by_genus) < rule["min_conserved_genera"]:
        return False
    representatives = sorted((best_bit_hit(group) for group in by_genus.values()),
                             key=lambda hit: hit["bitscore"], reverse=True)
    cutoff = representatives[min(len(representatives), rule["top_genera"]) - 1]["bitscore"]
    top = [hit for hit in representatives if hit["bitscore"] >= cutoff]
    near = sum(hit["pident"] >= rule["min_identity"] and
               min(hit["qcov"], hit["scov"]) >= rule["min_coverage"] for hit in top)
    return near >= rule["min_conserved_genera"] and near / len(top) >= rule["min_conserved_fraction"]


def apply_top_rbh_hgt(row, hits):
    """Call limited-support HGT from an outside top or co-top among retained RBHs."""
    top_group = row["top_hit_group"]
    if row["inheritance_call"] != "unresolved" or top_group not in ("distal", "tied"):
        return
    if broadly_conserved_short_rbh(int(row.get("protein_length") or 0), hits):
        row["flags"] = ";".join(filter(None, (row["flags"], "broadly_conserved_short_rbh")))
        return
    flags = [row["flags"], "hgt_cross_group_top_tie" if top_group == "tied" else "hgt_outside_top_rbh"]
    if row["top_distal_taxon_species"] == 1:
        flags.append("hgt_single_species_top_outside_taxon")
    row.update(inheritance_call="hgt_candidate", hgt_support="limited", flags=";".join(filter(None, flags)))


def smooth_and_regions(scored, window=5, min_valid=3, threshold=0.15,
                       max_gap_bp=10000, min_region_orfs=3, *, origin_spanning_orfs=()):
    if window < 1 or window % 2 == 0:
        raise ValueError("Window size must be a positive odd number")
    if not 1 <= min_valid <= window:
        raise ValueError("min-valid must be between 1 and window")
    if min_region_orfs < 1:
        raise ValueError("min-region-orfs must be positive")
    # Split at contig boundaries and at large intergenic gaps. Circular origin
    # wrapping is not assumed. Edge windows are clipped and explicitly marked.
    origin_spanning_orfs = set(origin_spanning_orfs)
    blocks, block = [], []
    for row in sorted(scored, key=lambda r: (r["contig"], r["start"], r["end"], r["orf_id"])):
        if row["orf_id"] in origin_spanning_orfs:
            row.setdefault("eligible_for_orf_call", row["eligible_for_window"])
            flag = "circular_origin_ineligible_for_linear_windows"
            flags = row.get("flags", "").split(";")
            if flag not in flags:
                row["flags"] = ";".join(filter(None, [*flags, flag]))
            row.update(eligible_for_window=False, window_score=None, window_orfs=None,
                       window_valid_orfs=None, window_edge=None, window_start=None, window_end=None,
                       window_donor_taxon="", window_donor_agreement=None, region_candidate=False)
            continue
        if block and (row["contig"] != block[-1]["contig"] or row["start"] - block[-1]["end"] - 1 > max_gap_bp):
            blocks.append(block)
            block = []
        block.append(row)
    if block:
        blocks.append(block)
    radius = window // 2
    for block in blocks:
        for i, row in enumerate(block):
            neighborhood = block[max(0, i - radius):i + radius + 1]
            valid = [r for r in neighborhood if r["eligible_for_window"] and r["orf_score"] is not None]
            value = sum(r["orf_score"] for r in valid) / len(valid) if len(valid) >= min_valid else None
            positive = [r for r in valid if r["orf_score"] > 0 and r["donor_taxon"]]
            consensus = Counter(r["donor_taxon"] for r in positive)
            taxon, support = sorted(consensus.items(), key=lambda x: (-x[1], x[0]))[0] if consensus else ("", 0)
            row.update(window_score=value, window_orfs=len(neighborhood), window_valid_orfs=len(valid),
                       window_edge=len(neighborhood) < window, window_start=neighborhood[0]["start"],
                       window_end=max(r["end"] for r in neighborhood),
                       window_donor_taxon=taxon, window_donor_agreement=support / len(positive) if positive else None,
                       region_candidate=value is not None and value >= threshold)
    regions = []
    for block in blocks:
        run = []
        def emit():
            if len(run) < min_region_orfs:
                return
            signals = [r for r in run if r["eligible_for_window"] and r["orf_score"] is not None]
            donor_counts = Counter(r["donor_taxon"] for r in signals if r["orf_score"] > 0 and r["donor_taxon"])
            donor, count = sorted(donor_counts.items(), key=lambda x: (-x[1], x[0]))[0] if donor_counts else ("", 0)
            regions.append({"region_id": f"candidate_{len(regions) + 1}", "contig": run[0]["contig"],
                            "start": run[0]["start"], "end": max(r["end"] for r in run),
                            "n_orfs": len(run), "n_scored_orfs": len(signals),
                            "mean_window_score": sum(r["window_score"] for r in run) / len(run),
                            "mean_raw_score": sum(r["orf_score"] for r in signals) / len(signals) if signals else None,
                            "donor_taxon": donor, "donor_agreement": count / sum(donor_counts.values()) if donor_counts else None,
                            "orf_ids": ";".join(r["orf_id"] for r in run),
                            "boundary_note": "boundaries are smoothed candidate centers, not inferred transfer breakpoints"})
        for row in block:
            if row["region_candidate"]:
                run.append(row)
            else:
                emit()
                run = []
        emit()
    return scored, regions
