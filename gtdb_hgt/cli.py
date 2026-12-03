from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from tempfile import TemporaryDirectory

from . import __version__
from .branch_distances import has_plot_input, parse_focal_points, plot_branch_distances
from .composition import composition_tracks
from .enrichment import load_functional, run_emapper
from .gene_context import gene_context
from .core import (DISTAL_SCORE_METHODS, ORTHOLOGOUS_FALLBACK_MIN_IDENTITY, ORTHOLOGOUS_MARGIN, SCORE_DEFINITIONS,
                   SHORT_RBH_CONSERVATION,
                   apply_close_rbh_orthology, apply_top_rbh_hgt, collect_hits, inheritance_call,
                   score_definition, score_genes, self_scores, smooth_and_regions)
from .gene_phylogenies import infer_gene_phylogenies
from .io import (DEFAULT_EVALUE, RANKS, canonical_accession, digest, dump_json, lineage, prepare_genbank,
                 read_genes, read_subject_map, read_taxonomy, tax_key, tsv_write)
from .mobile import annotate_mobile
from .report import write_report
from .rbh import retain_reciprocal_hits
from .search import SENSITIVITY_MODES, build_db, search, search_self
from .storage import SpeciesHitStore
from .sankey import assign_orfs_by_rank, DISPLAY_RANKS, attach_regions, write_sankey, replot_from_run
from .distribution import plot_from_run as plot_distributions


def add_mobile_options(p):
    options = p.add_mutually_exclusive_group()
    options.add_argument("--genomad-db", type=Path, help="Run ISEScan, MobileElementFinder and geNomad with this database")
    options.add_argument("--mobile-tool-results", type=Path, help="Import predictions from a previous mobile annotation run's raw directory")
    p.add_argument("--isescan", default="isescan.py", help="ISEScan executable")
    p.add_argument("--mefinder", default="mefinder", help="MobileElementFinder executable")
    p.add_argument("--genomad", default="genomad", help="geNomad executable")


def annotate_from_args(a, source, genes, out):
    return annotate_mobile(source, genes, out, threads=a.threads, isescan=a.isescan, mefinder=a.mefinder,
                           genomad=a.genomad, genomad_db=a.genomad_db, tool_results=a.mobile_tool_results)


def add_sankey_options(p):
    p.add_argument("--sankey-method", choices=("best-hit", "median"), default="best-hit",
                   help="Best-hit taxonomy view (default), or legacy genus-median comparison")
    p.add_argument("--sankey-min-species", type=int, default=2)
    p.add_argument("--sankey-margin", type=float, default=0.01,
                   help="Relative score gap (default 0.01 = 1%%): flag close alternatives in best-hit mode; ambiguous in median mode")
    p.add_argument("--sankey-max-contigs", type=int, default=20)
    p.add_argument("--sankey-max-taxa", type=int, default=12)


def add_phylogeny_options(p, required=False):
    p.add_argument("--phylogeny-dir", type=Path, required=required,
                   help="Saved host/gene tree pairs by ORF; generates the branch distance report automatically")
    p.add_argument("--host-tree", type=Path, help="Optional shared host Newick instead of a host tree per ORF")
    p.add_argument("--query-tip", help="Query leaf name if tips.tsv does not identify it")
    p.add_argument("--focus", action="append", metavar="ORF=TIP",
                   help="Override the automatically highlighted reference tip for this ORF")


def add_inference_options(p, *, required=False):
    p.add_argument("--reference-faa", type=Path, required=required, help="Encoded proteins.faa for RBH scoring or gene trees")
    p.add_argument("--tree-jobs", type=int, default=4, help="Maximum concurrent gene tree builds")
    p.add_argument("--tree-max-refs", type=int, default=48, help="Maximum reference species per gene tree")
    p.add_argument("--tree-min-coverage", type=float, help="Override the scoring coverage for tree and distance plots")
    p.add_argument("--mafft", default="mafft", help="MAFFT executable")
    p.add_argument("--fasttree", default="FastTree", help="FastTree executable")


def add_analysis(p):
    p.add_argument("--query-dna", type=Path, help="Query genome FASTA or GenBank for sequence composition tracks")
    add_mobile_options(p)
    p.add_argument("--taxonomy", type=Path, required=True, help="GTDB taxonomy TSV/gz; actual genomes in the search DB")
    q = p.add_mutually_exclusive_group(required=True)
    q.add_argument("--query-taxonomy", help="Seven-rank GTDB lineage for the host genome")
    q.add_argument("--query-genome", help="Host genome accession present in taxonomy table")
    p.add_argument("--subject-map", type=Path, help="For existing DB IDs: TSV with sseqid, genome_id")
    p.add_argument("--reference-genomes", type=Path, help="One genome ID per line; restrict taxonomy to actual DB genomes")
    p.add_argument("--close-rank", choices=RANKS[1:-1], default="genus", help="Close-group boundary (default genus)")
    p.add_argument("--donor-rank", choices=RANKS[1:-1], default="genus", help="Distal hit aggregation rank (default genus)")
    p.add_argument("--self-exclude-rank", choices=("none", "species", "genus"), default="species")
    p.add_argument("--min-close-species", type=int, default=3, help="Minimum distinct close reference species for window eligibility")
    p.add_argument("--min-donor-species", type=int, default=2)
    p.add_argument("--missing-close", choices=("zero", "na"), default="zero",
                   help="Explicit close-hit censoring policy: zero (flagged) or NA")
    p.add_argument("--score-method", choices=SCORE_DEFINITIONS, default="adaptive",
                   help="Adaptive upper-hit medians (default), or medians of all hits, on the close side")
    p.add_argument("--distal-score", choices=DISTAL_SCORE_METHODS, default="top-hit",
                   help="Score each supported distal taxon using its top hit (default) or a median")
    p.add_argument("--hit-mode", choices=("rbh", "forward"), default="rbh",
                   help="Score reciprocal best hits (default) or use the previous forward-only approach")
    p.add_argument("--rbh-coverage-fallback", action=argparse.BooleanOptionalAction, default=True,
                   help="Try 50%% query and subject coverage in both directions for ORFs with zero primary RBHs (default: on)")
    p.add_argument("--min-query-cover", type=float, help="Minimum query coverage (default 0.8 with RBH)")
    p.add_argument("--min-subject-cover", type=float, help="Minimum subject coverage (default 0.8 with RBH)")
    p.add_argument("--min-hit-quality", type=float, default=0.5,
                   help="WAAFLE-inspired protein quality floor: identity/100 * query coverage * subject coverage (default 0.5, provisional; 0 disables). Keeps comparison hits; weak evidence becomes NA.")
    p.add_argument("--evalue", type=float, default=DEFAULT_EVALUE, help=f"Maximum E-value (default {DEFAULT_EVALUE:g})")
    p.add_argument("--window", type=int, default=5, help="Odd count of adjacent ORFs (default 5)")
    p.add_argument("--min-valid", type=int, default=3)
    p.add_argument("--max-gap-bp", type=int, default=10000)
    p.add_argument("--threshold", type=float, default=0.15, help="Provisional score threshold for HGT candidates and regions")
    p.add_argument("--min-region-orfs", type=int, default=3)
    p.add_argument("--database-label", default="GTDB reference database (release not verified)")
    p.add_argument("--sankey", action="store_true", help="Write offline interactive contig taxonomy Sankey plot")
    p.add_argument("--sankey-rank", choices=RANKS[1:-1], default="genus")
    add_sankey_options(p)
    p.add_argument("--hit-distributions", action="store_true", help="Write species-best distribution pages for all ORFs (may create large outputs)")
    p.add_argument("--distribution-orf", action="append", help="Generate a distribution only for this ORF; repeat for multiple ORFs")
    p.add_argument("--distribution-rank", choices=DISPLAY_RANKS, default="genus")
    p.add_argument("--distribution-max-taxa", type=int, default=12)
    add_phylogeny_options(p)
    add_functional_options(p)


def add_functional_options(p):
    f = p.add_argument_group("functional annotation and enrichment")
    source = f.add_mutually_exclusive_group()
    source.add_argument("--eggnog-annotations", type=Path,
                        help="eggNOG-mapper .emapper.annotations for the query ORFs; adds an enrichment panel")
    source.add_argument("--eggnog-data-dir", type=Path,
                        help="Run eggNOG-mapper (DIAMOND mode) on the query proteins with this database directory")
    f.add_argument("--emapper", default="emapper.py", help="eggNOG-mapper executable")
    f.add_argument("--go-obo", type=Path, help="GO OBO file (go-basic.obo) to name GO terms and split namespaces")
    f.add_argument("--term-names", type=Path, action="append",
                   help="TSV of term ID and name, e.g. KEGG REST list/pathway or list/module; repeatable")

def add_search(p):
    p.add_argument("--diamond", default="diamond")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--sensitivity", choices=SENSITIVITY_MODES, default="very-sensitive",
                   help="DIAMOND search mode; very-sensitive is the sensitivity-preserving default; faster/fast favor close matches; default omits mode flags")
    p.add_argument("--max-target-seqs", type=int, default=0, help="0 = no target count cap (default); significance filters still apply")


def parser():
    p = argparse.ArgumentParser(description="HGT_Finder: ORF similarity distribution + rolling region screening")
    p.add_argument("--version", action="version", version=__version__)
    commands = p.add_subparsers(dest="command", required=True)
    prep = commands.add_parser("prepare", help="Extract translated ORFs and coordinates from GenBank")
    prep.add_argument("--genbank", required=True, type=Path)
    prep.add_argument("--out", required=True, type=Path)
    mobile = commands.add_parser("annotate-mobile", help="Annotate IS, transposons and phage evidence on query ORFs")
    mobile.add_argument("--query-dna", required=True, type=Path)
    mobile.add_argument("--genes", required=True, type=Path)
    mobile.add_argument("--out", required=True, type=Path)
    mobile.add_argument("--threads", type=int, default=4)
    add_mobile_options(mobile)
    build = commands.add_parser("build-db", help="Build encoded DIAMOND DB from per-genome protein FAA files")
    build.add_argument("--proteins", required=True, type=Path, help="Directory or tar archive of per-genome FAA files")
    build.add_argument("--taxonomy", required=True, type=Path)
    build.add_argument("--out", required=True, type=Path)
    build.add_argument("--database-label", default="GTDB R232 (user-supplied source)")
    build.add_argument("--diamond", default="diamond")
    build.add_argument("--threads", type=int, default=4)
    scan = commands.add_parser("search", help="Run DIAMOND with unlimited target count by default")
    scan.add_argument("--query-faa", required=True, type=Path)
    scan.add_argument("--db", required=True, type=Path)
    scan.add_argument("--out", required=True, type=Path)
    scan.add_argument("--evalue", type=float, default=DEFAULT_EVALUE, help=f"Maximum E-value (default {DEFAULT_EVALUE:g})")
    add_search(scan)
    ana = commands.add_parser("analyze", help="Analyze saved 14-column DIAMOND hits with query coordinates")
    ana.add_argument("--hits", required=True, type=Path)
    ana.add_argument("--self-hits", required=True, type=Path)
    ana.add_argument("--genes", required=True, type=Path)
    ana.add_argument("--out", required=True, type=Path)
    ana.add_argument("--query-faa", type=Path, help="Translated ORFs for RBH scoring or gene trees")
    ana.add_argument("--threads", type=int, default=4, help="DIAMOND threads for reciprocal searching")
    ana.add_argument("--diamond", default="diamond")
    ana.add_argument("--assume-unlimited-hits", action="store_true", help="Explicit attestation for external hit files without search manifest")
    add_analysis(ana)
    add_inference_options(ana)
    run = commands.add_parser("run", help="Complete local workflow from GenBank or FAA + genes TSV")
    q = run.add_mutually_exclusive_group(required=True)
    q.add_argument("--genbank", type=Path)
    q.add_argument("--query-faa", type=Path)
    run.add_argument("--genes", type=Path, help="Required with --query-faa")
    run.add_argument("--db", type=Path, required=True)
    run.add_argument("--out", type=Path, required=True)
    add_search(run)
    add_analysis(run)
    add_inference_options(run)
    plot = commands.add_parser("sankey", help="Replot saved genus summaries without rerunning searches or HGT scores")
    plot.add_argument("--run-dir", required=True, type=Path)
    plot.add_argument("--out", required=True, type=Path)
    plot.add_argument("--min-hit-quality", type=float, default=0.5,
                      help="Plot-only top-hit quality floor (default 0.5; 0 disables); HGT scores and regions are retained")
    plot.add_argument("--quality-audit", type=Path,
                      help="Audited top_hit_quality.tsv for an older run without saved quality metrics")
    add_sankey_options(plot)
    dist = commands.add_parser("distribution", help="Plot individual species-best hits from a saved SQLite store; no search or rescoring")
    dist.add_argument("--run-dir", required=True, type=Path)
    dist.add_argument("--out", required=True, type=Path)
    selection = dist.add_mutually_exclusive_group(required=True)
    selection.add_argument("--orf-id", action="append", help="ORF ID; repeat to select several")
    selection.add_argument("--all-orfs", action="store_true", help="Generate separate pages for every ORF")
    dist.add_argument("--taxonomy", type=Path, help="Original taxonomy TSV for a legacy SQLite store")
    dist.add_argument("--subject-map", type=Path, help="Subject ID mapping for legacy non-encoded protein IDs")
    dist.add_argument("--rank", dest="distribution_rank", choices=DISPLAY_RANKS, default="genus")
    dist.add_argument("--max-taxa", dest="distribution_max_taxa", type=int, default=12)
    dist.add_argument("--min-hit-quality", type=float, default=.5, help="Quality marking/filter threshold (default .5); all comparison points shown initially")
    phylo = commands.add_parser("branch-distances", help="Compare saved host and gene tree branch lengths in an offline report")
    add_phylogeny_options(phylo, required=True)
    phylo.add_argument("--out", type=Path, required=True)
    phylo.add_argument("--orf-id", action="append", help="Select an ORF; default plots all available tree pairs")
    phylo.add_argument("--taxonomy", type=Path, help="Fallback GTDB taxonomy for tree tips")
    phylo.add_argument("--scores", type=Path, help="Optional orf_scores.tsv for gene and product labels")
    infer = commands.add_parser("infer-phylogenies", help="Build and plot gene trees across a completed run")
    infer.add_argument("--run-dir", required=True, type=Path)
    infer.add_argument("--out", required=True, type=Path)
    infer.add_argument("--host-tree", required=True, type=Path)
    infer.add_argument("--query-tip", help="Query genome's host-tree tip, required if absent from the run record")
    infer.add_argument("--query-faa", type=Path, help="Translated ORFs; defaults to run-dir/input/query.faa")
    infer.add_argument("--diamond", default="diamond")
    add_inference_options(infer, required=True)
    return p


def validate(a):
    infer = bool(getattr(a, "host_tree", None) and not getattr(a, "phylogeny_dir", None)
                 and hasattr(a, "reference_faa"))
    if getattr(a, "query_dna", None):
        if not a.query_dna.is_file():
            raise ValueError("--query-dna must be an existing FASTA or GenBank file")
        if getattr(a, "genbank", None):
            raise ValueError("--genbank already supplies the query DNA; use --query-dna with saved hits or query proteins")
    if hasattr(a, "phylogeny_dir"):
        if not a.phylogeny_dir and not infer and (a.host_tree or a.query_tip or a.focus):
            raise ValueError("--query-tip and --focus need --phylogeny-dir or a host tree for inference")
        if a.phylogeny_dir and not a.phylogeny_dir.is_dir():
            raise ValueError("--phylogeny-dir must be an existing directory")
        if a.host_tree and not a.host_tree.is_file():
            raise ValueError("--host-tree must be an existing Newick file")
        a.focal_points = parse_focal_points(a.focus)
    if infer:
        if not a.host_tree.is_file():
            raise ValueError("--host-tree must be an existing Newick file")
        if (a.tree_jobs < 1 or a.tree_max_refs < 4 or
                (a.tree_min_coverage is not None and not 0 < a.tree_min_coverage <= 1)):
            raise ValueError("Require positive --tree-jobs, --tree-max-refs >= 4 and coverage in (0, 1]")
    if hasattr(a, "distribution_max_taxa") and a.distribution_max_taxa < 1:
        raise ValueError("Distribution display limit must be positive")
    if hasattr(a, "min_hit_quality") and (not math.isfinite(a.min_hit_quality) or not 0 <= a.min_hit_quality <= 1):
        raise ValueError("min-hit-quality must be finite and between 0 and 1")
    if hasattr(a, "threads") and a.threads < 1:
        raise ValueError("threads must be positive")
    if hasattr(a, "max_target_seqs") and a.max_target_seqs < 0:
        raise ValueError("max-target-seqs cannot be negative")
    if hasattr(a, "evalue") and (not math.isfinite(a.evalue) or a.evalue <= 0):
        raise ValueError("evalue must be finite and positive")
    if hasattr(a, "close_rank"):
        default_coverage = .8 if a.hit_mode == "rbh" else (.6 if a.score_method == "adaptive" else .5)
        for option in ("min_query_cover", "min_subject_cover"):
            if getattr(a, option) is None:
                setattr(a, option, default_coverage)
        if a.self_exclude_rank != "none" and RANKS.index(a.self_exclude_rank) <= RANKS.index(a.close_rank):
            raise ValueError("Self-exclude rank must be narrower than close rank")
        if a.min_close_species < 1 or a.min_donor_species < 1:
            raise ValueError("Species count requirements must be positive")
        if not 0 <= a.min_query_cover <= 1 or not 0 <= a.min_subject_cover <= 1:
            raise ValueError("Coverage fractions must be between 0 and 1")
        if a.hit_mode == "rbh" and min(a.min_query_cover, a.min_subject_cover) < .8:
            raise ValueError("RBH scoring requires at least 0.8 coverage on both proteins")
        if a.max_gap_bp < 0 or a.min_region_orfs < 1:
            raise ValueError("max-gap-bp must be nonnegative and min-region-orfs positive")
        if not math.isfinite(a.threshold):
            raise ValueError("threshold must be finite")
        if a.window < 1 or a.window % 2 == 0 or not 1 <= a.min_valid <= a.window:
            raise ValueError("Window must be positive odd; min-valid must be between 1 and window")
    if hasattr(a, "sankey_min_species"):
        if a.sankey_min_species < 1 or a.sankey_max_contigs < 1 or a.sankey_max_taxa < 1:
            raise ValueError("Sankey species requirement and display limits must be positive")
        if not math.isfinite(a.sankey_margin) or not 0 <= a.sankey_margin < 1:
            raise ValueError("Sankey margin must be finite and between 0 (inclusive) and 1 (exclusive)")


def search_provenance(hits):
    path = hits.with_suffix(hits.suffix + ".json")
    return json.loads(path.read_text()) if path.exists() else {}


def resolve_protein_inputs(a):
    if a.hit_mode != "rbh" and not (a.host_tree and not a.phylogeny_dir):
        return
    provenance = search_provenance(a.hits) if a.command == "analyze" else {}
    db = getattr(a, "db", None)
    if not db and provenance.get("database"):
        db = Path(provenance["database"])
    if a.reference_faa is None and db:
        a.reference_faa = db.parent / "proteins.faa"
    if a.query_faa is None and provenance.get("query"):
        a.query_faa = Path(provenance["query"])
    if not a.reference_faa or not a.reference_faa.is_file():
        raise ValueError("RBH scoring or tree inference needs --reference-faa (encoded proteins.faa from build-db)")
    if not getattr(a, "genbank", None) and (not a.query_faa or not a.query_faa.is_file()):
        raise ValueError("RBH scoring or tree inference needs --query-faa (translated ORFs)")


def retain_fallback_hits(a, disk, counts, genes, taxa, query_tax, subject_map, folder):
    primary_orfs = {orf for (orf,) in disk.db.execute("SELECT DISTINCT q FROM hits")}
    missing = {g["orf_id"] for g in genes} - primary_orfs
    coverage = .5
    stats = dict(min_coverage=coverage, attempted_orfs=len(missing), orf_ids=[], reciprocal_species_hits=0)
    if not missing:
        return stats
    print(f"Checking {len(missing):,} ORFs with no primary RBHs at {coverage:.0%} bidirectional coverage", flush=True)
    with TemporaryDirectory(dir=folder) as temp:
        scratch = Path(temp)
        fallback = SpeciesHitStore(scratch / "fallback.sqlite", taxa, a.close_rank, a.donor_rank, query_tax)
        try:
            _, fallback_counts, _ = collect_hits(a.hits, taxa, query_tax, a.close_rank, a.donor_rank,
                                                 a.self_exclude_rank, a.query_genome, subject_map, a.evalue,
                                                 coverage, coverage, fallback, query_ids=missing)
            stats.update(retain_reciprocal_hits(fallback.db, a.query_faa, a.reference_faa, scratch,
                                               diamond=a.diamond, jobs=a.threads, coverage=coverage, evalue=a.evalue))
            stats["orf_ids"] = [orf for (orf,) in fallback.db.execute("SELECT DISTINCT q FROM hits ORDER BY q")]
            for orf in stats["orf_ids"]:
                counts[orf] = fallback_counts[orf]
                for hit in fallback.get(orf).values():
                    disk.put(orf, tax_key(hit["tax"], "species"), hit)
            disk.flush()
        finally:
            fallback.close()
        if (scratch / "reverse_search.log").is_file():
            shutil.copyfile(scratch / "reverse_search.log", folder / "fallback_reverse_search.log")
    return stats


def analyze(a, folder: Path):
    taxa = read_taxonomy(a.taxonomy)
    query_tax = lineage(a.query_taxonomy) if a.query_taxonomy else taxa.get(canonical_accession(a.query_genome))
    if query_tax is None:
        raise ValueError("Host genome not found in taxonomy table")
    if a.reference_genomes:
        available = {canonical_accession(s) for s in a.reference_genomes.read_text().splitlines() if s.strip()}
        unknown = available - set(taxa)
        if unknown:
            raise ValueError(f"Reference genome list has missing taxonomy: {sorted(unknown)[:5]}")
        taxa = {g: t for g, t in taxa.items() if g in available}
    if not taxa:
        raise ValueError("No reference genomes after filtering")
    genes = read_genes(a.genes)
    dna_source = a.query_dna or getattr(a, "genbank", None)
    mobile = None
    if a.genomad_db or a.mobile_tool_results:
        if not dna_source:
            raise ValueError("Mobile-element annotation requires --query-dna or --genbank")
        annotations, mobile = annotate_from_args(a, dna_source, genes, folder / "mobile")
        for gene in genes:
            gene.update(annotations[gene["orf_id"]])
        for key in ("regions_tsv", "overlaps_tsv", "orfs_tsv"):
            mobile[key] = "mobile/" + mobile[key]
    composition = composition_tracks(dna_source, genes) if dna_source else None
    origin_spanning_orfs = set((composition or {}).get("origin_spanning", {}))
    origin_spanning_orfs.update(g["orf_id"] for g in genes if g.get("origin_spanning") == "True")
    if a.distribution_orf:
        unknown_orfs = set(a.distribution_orf) - {g["orf_id"] for g in genes}
        if unknown_orfs:
            raise ValueError(f"Unknown distribution ORF IDs: {sorted(unknown_orfs)[:5]}")
    selfs = self_scores(a.self_hits)
    subject_map = read_subject_map(a.subject_map)
    provenance = search_provenance(a.hits)
    unlimited = provenance.get("max_target_seqs") == 0 or getattr(a, "assume_unlimited_hits", False)
    missing_policy = a.missing_close
    warnings = []
    source_evalue = provenance.get("evalue")
    if source_evalue is not None and source_evalue < a.evalue:
        warnings.append(f"The saved forward search used E-value {source_evalue:g}. Rerun the forward search to recover hits up to {a.evalue:g}.")
    if a.hit_mode == "rbh" and provenance.get("max_target_seqs", 0) not in (None, 0):
        warnings.append("The input forward search already limited hits per query.")
    if not unlimited and missing_policy == "zero":
        missing_policy = "na"
        warnings.append("Missing-close policy changed to NA: unlimited hit output was not verified.")
    disk = SpeciesHitStore(folder / "species_hits.sqlite", taxa, a.close_rank, a.donor_rank, query_tax)
    rbh_stats = None
    fallback_orfs = set()
    try:
        best, counts, audit = collect_hits(a.hits, taxa, query_tax, a.close_rank, a.donor_rank,
                                         a.self_exclude_rank, a.query_genome, subject_map, a.evalue,
                                         a.min_query_cover, a.min_subject_cover, disk)
        if a.hit_mode == "rbh":
            rbh_stats = retain_reciprocal_hits(disk.db, a.query_faa, a.reference_faa, folder,
                                               diamond=a.diamond, jobs=a.threads, coverage=.8, evalue=a.evalue)
            if a.rbh_coverage_fallback:
                fallback = retain_fallback_hits(a, disk, counts, genes, taxa, query_tax, subject_map, folder)
                rbh_stats["coverage_fallback"] = fallback
                fallback_orfs = set(fallback["orf_ids"])
        scored, summaries = score_genes(genes, best, counts, selfs, taxa, query_tax,
                                       a.close_rank, a.donor_rank, a.self_exclude_rank, a.query_genome,
                                       a.min_close_species, a.min_donor_species, missing_policy, a.min_hit_quality,
                                       score_method=a.score_method, distal_score_method=a.distal_score)
        for row in scored:
            row["inheritance_call"] = inheritance_call(row, a.threshold, a.min_close_species)
            row["hgt_support"] = ""
            coverage_fallback = row["orf_id"] in fallback_orfs
            if coverage_fallback:
                row["flags"] = ";".join(filter(None, (row["flags"], "rbh_50pct_fallback")))
            if a.hit_mode != "rbh" or row["inheritance_call"] != "unresolved" or not row["top_hit_group"]:
                continue
            hits = best.get(row["orf_id"], {}).values()
            if row["top_hit_group"] == "close":
                close = [hit for hit in hits if hit["group"] == "close"]
                best_distal = max((hit["bitscore"] for hit in hits if hit["group"] == "distal"), default=None)
                apply_close_rbh_orthology(row, close, best_distal, coverage_fallback=coverage_fallback)
            else:
                apply_top_rbh_hgt(row, hits)
        assignments = assign_orfs_by_rank(genes, best, query_tax, DISPLAY_RANKS,
                                         a.sankey_min_species, a.sankey_margin, a.sankey_method) if a.sankey else None
    finally:
        disk.close()
    usable = sum(r["eligible_protein_hits"] for r in scored)
    if usable == 0:
        raise ValueError("No taxonomy-mapped eligible hits for any ORF. Check ID mapping, taxonomy, self exclusions and coverage filters.")
    scored, regions = smooth_and_regions(scored, a.window, a.min_valid, a.threshold,
                                         a.max_gap_bp, a.min_region_orfs, origin_spanning_orfs=origin_spanning_orfs)
    context_summary = None
    if dna_source:
        context_values, context_summary = gene_context(dna_source, scored)
        for row in scored:
            row.update(context_values[row["orf_id"]])
    tsv_write(folder / "orf_scores.tsv", scored)
    region_fields = ["region_id", "contig", "start", "end", "n_orfs", "n_scored_orfs", "mean_window_score", "mean_raw_score", "donor_taxon", "donor_agreement", "orf_ids", "boundary_note"]
    tsv_write(folder / "regions.tsv", regions, region_fields)
    tsv_write(folder / "taxon_summaries.tsv", summaries,
              ["orf_id", "group", "taxon", "species_count", "median_bitscore", "min_bitscore", "max_bitscore"])
    parameters = {k: getattr(a, k) for k in ("close_rank", "donor_rank", "self_exclude_rank", "min_close_species", "min_donor_species", "min_query_cover", "min_subject_cover", "min_hit_quality", "evalue", "window", "min_valid", "max_gap_bp", "threshold", "min_region_orfs")}
    parameters["missing_close"] = missing_policy
    parameters["score_method"] = a.score_method
    parameters["distal_score"] = a.distal_score
    parameters["hit_mode"] = a.hit_mode
    parameters["orthologous_margin"] = ORTHOLOGOUS_MARGIN
    if a.hit_mode == "rbh":
        parameters["rbh_coverage_fallback"] = a.rbh_coverage_fallback
        parameters["hgt_top_rbh"] = True
        parameters["short_rbh_conservation"] = SHORT_RBH_CONSERVATION
        parameters["orthology_narrow_margin_rbh"] = True
        if a.rbh_coverage_fallback:
            parameters["orthologous_fallback_min_identity"] = ORTHOLOGOUS_FALLBACK_MIN_IDENTITY
    manifest = {"version": __version__, "created_utc": datetime.now(timezone.utc).isoformat(),
                "database_label": a.database_label, "query_taxonomy": query_tax, "query_genome": a.query_genome,
                "parameters": parameters, "warnings": warnings, "search": provenance,
                "score_definition": score_definition(a.score_method, a.distal_score),
                "quality_definition": "protein adaptation of WAAFLE: (pident / 100) * qcov * scov; no contig-end correction or multi-hit per-site merging; provisional floor on top bit-score hit, also donor-bin top hit for positive ORF scores; comparison hits retained",
                "candidate_status": "provisional similarity screen; not HGT probability or validated event direction",
                "counts": {"orfs": len(scored), "window_eligible_orfs": sum(r["eligible_for_window"] for r in scored),
                           "quality_excluded_orfs": sum(r["quality_status"] in ("low_top_hit_quality", "low_donor_hit_quality", "unavailable") for r in scored),
                           "raw_hits": audit.get("raw_hits", 0), "unknown_taxonomy_hits": audit.get("unknown_taxonomy", 0), "regions": len(regions)},
                "inputs": {"hits": str(a.hits.resolve()), "self_hits": str(a.self_hits.resolve()),
                           "genes": str(a.genes.resolve()), "taxonomy": str(a.taxonomy.resolve()),
                           "taxonomy_sha256": digest(a.taxonomy), "genes_sha256": digest(a.genes)}}
    if origin_spanning_orfs:
        manifest["linear_window_origin_crossing_orfs"] = sorted(origin_spanning_orfs)
    if mobile:
        manifest["mobile_annotations"] = mobile
    if context_summary:
        manifest["gene_context"] = context_summary
    functional = None
    annotations_path = a.eggnog_annotations
    if a.eggnog_data_dir:
        if not a.query_faa or not a.query_faa.is_file():
            raise ValueError("--eggnog-data-dir needs the query protein FASTA (--query-faa)")
        annotations_path = run_emapper(a.query_faa, folder / "eggnog", a.eggnog_data_dir,
                                       threads=a.threads, executable=a.emapper)
    if annotations_path:
        functional = load_functional(annotations_path, a.go_obo, a.term_names)
        manifest["functional_annotation"] = dict(
            source=functional["source"], annotations=str(Path(annotations_path).resolve()),
            annotated_orfs=sum(r["orf_id"] in functional["annotations"] for r in scored),
            go_obo=str(a.go_obo.resolve()) if a.go_obo else None,
            term_names=[str(p.resolve()) for p in a.term_names or ()],
            test="one-sided Fisher exact test per term against genes annotated in the same database; Benjamini-Hochberg FDR")
    if rbh_stats is not None:
        manifest["rbh"] = {**rbh_stats, "query_faa": str(a.query_faa.resolve()),
                           "reference_faa": str(a.reference_faa.resolve())}
    if a.subject_map:
        manifest["inputs"]["subject_map"] = str(a.subject_map.resolve())
    if a.hit_distributions or a.distribution_orf:
        dump_json(folder / "run.json", manifest)
        distribution_result = plot_distributions(folder, folder / "hit_distributions", a.distribution_orf,
                                                a.distribution_rank, a.distribution_max_taxa, a.min_hit_quality)
        manifest["hit_distributions"] = {"index": "hit_distributions/index.html",
                                         "orf_ids": [r["orf_id"] for r in distribution_result["entries"]]}
    if a.sankey:
        manifest["sankey"] = {"rank": a.sankey_rank, "min_species": a.sankey_min_species,
                              "margin": a.sankey_margin, "max_contigs": a.sankey_max_contigs,
                              "max_taxa": a.sankey_max_taxa,
                              "method": a.sankey_method,
                              "min_hit_quality": a.min_hit_quality,
                              "interpretation": "taxonomy of strongest filtered hit; close alternatives retained; not HGT probability, GUNC score or contamination fraction"}
        if "hit_distributions" in manifest:
            manifest["sankey"].update(distribution_index=manifest["hit_distributions"]["index"],
                                      distribution_orfs=manifest["hit_distributions"]["orf_ids"])
        rows_by_rank = {rank: attach_regions(values, scored, regions) for rank, values in assignments.items()}
        write_sankey(folder, rows_by_rank[a.sankey_rank], manifest, regions, rows_by_rank)
    if a.host_tree and not a.phylogeny_dir:
        dump_json(folder / "run.json", manifest)
        labels = {r["orf_id"]: r for r in scored}
        manifest["branch_distances"] = infer_and_plot(a, folder, folder / "gene_phylogenies", labels, report_root=folder)
    elif a.phylogeny_dir:
        available = {r["orf_id"]: r for r in scored}
        selected = [orf for orf in available if (a.phylogeny_dir / orf).parent == a.phylogeny_dir
                    and has_plot_input(a.phylogeny_dir / orf)]
        if not selected:
            raise ValueError("No saved phylogenies match the run's ORF IDs")
        branch_report = plot_branch_distances(a.phylogeny_dir, folder / "branch_distances",
                                               host_tree=a.host_tree, query_tip=a.query_tip,
                                               orfs=selected, focus=a.focal_points, taxonomies=taxa,
                                               labels=available, main_report=folder / "report.html")
        manifest["branch_distances"] = dict(index="branch_distances/index.html", **branch_report)
    if composition:
        manifest["composition"] = dict(query_dna=str(dna_source.resolve()), query_dna_sha256=digest(dna_source),
                                       window_sizes_bp=composition["sizes"], contigs=list(composition["contigs"]))
    dump_json(folder / "run.json", manifest)
    write_report(folder / "report.html", scored, regions, manifest, composition=composition, functional=functional)
    for warning in warnings:
        print("WARNING: " + warning, file=sys.stderr)
    print(json.dumps(manifest["counts"], ensure_ascii=False))
    print("Report: " + str((folder / "report.html").resolve()))


def read_score_labels(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        table = csv.DictReader(handle, delimiter="\t")
        if not table.fieldnames or "orf_id" not in table.fieldnames:
            raise ValueError(f"{path}: expected an orf_id column")
        labels = {}
        for row in table:
            orf = row["orf_id"]
            if not orf or orf in labels:
                raise ValueError(f"{path}: ORF IDs must be unique and nonempty")
            labels[orf] = row
        return labels


def infer_and_plot(a, run_dir, out, labels, *, report_root=None):
    if not labels:
        raise ValueError("Gene tree inference needs a run with at least one ORF")
    main_report = report_root / "report.html" if report_root is not None else None
    report_root = report_root or out
    query_faa = a.query_faa or run_dir / "input/query.faa"
    trees, selected = infer_gene_phylogenies(
        run_dir, query_faa, a.reference_faa, a.host_tree, out, labels,
        query_tip=a.query_tip or getattr(a, "query_genome", None), jobs=a.tree_jobs,
        max_refs=a.tree_max_refs, coverage=a.tree_min_coverage, diamond=a.diamond,
        mafft=a.mafft, fasttree=a.fasttree,
    )
    summary = dict(orfs=0, orf_ids=[])
    if selected:
        plotted = set(selected)
        focus = {orf: tip for orf, tip in getattr(a, "focal_points", {}).items() if orf in plotted}
        summary = plot_branch_distances(trees, out / "branch_distances", host_tree=a.host_tree,
                                        orfs=selected, focus=focus, labels=labels, status_href="../orf_status.tsv",
                                        input_orfs=len(labels), main_report=main_report)
        summary["index"] = (out / "branch_distances/index.html").relative_to(report_root).as_posix()
    summary["status_tsv"] = (out / "orf_status.tsv").relative_to(report_root).as_posix()
    summary["input_orfs"] = len(labels)
    return summary


def fresh_output(path: Path):
    if path.exists() and any(path.iterdir()):
        raise ValueError("Output directory must be empty; use a new path for each parameter comparison")
    path.mkdir(parents=True, exist_ok=True)


def main(argv=None):
    a = parser().parse_args(argv)
    try:
        validate(a)
        if a.command in ("run", "analyze"):
            resolve_protein_inputs(a)
        if a.command == "prepare":
            fresh_output(a.out)
            print(json.dumps(prepare_genbank(a.genbank, a.out)))
        elif a.command == "build-db":
            print(json.dumps(build_db(a.proteins, a.taxonomy, a.out, a.diamond, a.threads, a.database_label)))
        elif a.command == "annotate-mobile":
            fresh_output(a.out)
            _, manifest = annotate_from_args(a, a.query_dna, read_genes(a.genes), a.out)
            print(json.dumps(manifest["region_counts"], ensure_ascii=False))
        elif a.command == "search":
            print(json.dumps(search(a.query_faa, a.db, a.out, a.diamond, a.threads, a.evalue, a.max_target_seqs, a.sensitivity)))
        elif a.command == "analyze":
            fresh_output(a.out)
            analyze(a, a.out)
        elif a.command == "sankey":
            fresh_output(a.out)
            print(json.dumps(replot_from_run(a.run_dir, a.out, a.sankey_method,
                             a.sankey_min_species, a.sankey_margin,
                             a.sankey_max_contigs, a.sankey_max_taxa,
                             min_hit_quality=a.min_hit_quality,
                             quality_audit=a.quality_audit), ensure_ascii=False))
            print("Sankey: " + str((a.out / "sankey.html").resolve()))
        elif a.command == "distribution":
            fresh_output(a.out)
            result = plot_distributions(a.run_dir, a.out, a.orf_id, a.distribution_rank,
                                        a.distribution_max_taxa, a.min_hit_quality, a.taxonomy, a.subject_map)
            print(json.dumps({k: result[k] for k in ("orfs", "species_hits", "search_rerun", "hgt_scores_recomputed")}, ensure_ascii=False))
            print("Distributions: " + str((a.out / "index.html").resolve()))
        elif a.command == "branch-distances":
            labels = read_score_labels(a.scores) if a.scores else {}
            result = plot_branch_distances(a.phylogeny_dir, a.out, host_tree=a.host_tree,
                                           query_tip=a.query_tip, orfs=a.orf_id, focus=a.focal_points,
                                           taxonomies=read_taxonomy(a.taxonomy) if a.taxonomy else None,
                                           labels=labels)
            print(json.dumps(result, ensure_ascii=False))
            print("Branch distances: " + str((a.out / "index.html").resolve()))
        elif a.command == "infer-phylogenies":
            fresh_output(a.out)
            result = infer_and_plot(a, a.run_dir, a.out, read_score_labels(a.run_dir / "orf_scores.tsv"))
            dump_json(a.out / "report_manifest.json", result)
            print(json.dumps({"input_orfs": result["input_orfs"], "plotted_orfs": result["orfs"]}))
            if "index" in result:
                print("Branch distances: " + str((a.out / result["index"]).resolve()))
            print("ORF status: " + str((a.out / result["status_tsv"]).resolve()))
        elif a.command == "run":
            run_started = time.perf_counter()
            stages = {}
            def timed(name, function, *args):
                print(f"Starting stage: {name}", file=sys.stderr, flush=True)
                started = time.perf_counter()
                try:
                    return function(*args)
                finally:
                    stages[name] = time.perf_counter() - started
                    print(f"Elapsed stage: {name} = {stages[name]:.3f} seconds",
                          file=sys.stderr, flush=True)
            if a.query_faa and not a.genes:
                raise ValueError("--genes is required with --query-faa")
            fresh_output(a.out)
            if a.genbank:
                timed("orf_preparation", prepare_genbank, a.genbank, a.out / "input")
                a.query_faa, a.genes = a.out / "input/query.faa", a.out / "input/genes.tsv"
            a.hits, a.self_hits = a.out / "hits.tsv.gz", a.out / "self_hits.tsv"
            timed("reference_search", search, a.query_faa, a.db, a.hits, a.diamond, a.threads,
                  a.evalue, a.max_target_seqs, a.sensitivity)
            timed("self_comparison", search_self, a.query_faa, a.self_hits, a.diamond, a.threads, a.sensitivity, a.evalue)
            timed("scoring_and_reports", analyze, a, a.out)
            dump_json(a.out / "stage_timings.json",
                      {"clock": "time.perf_counter", "stages_seconds": stages,
                       "run_body_wall_seconds": time.perf_counter() - run_started,
                       "includes": "ORF preparation, searches, scoring, TSV and HTML/Sankey output",
                       "excludes": "interpreter startup, imports and database construction"})
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as e:
        print("ERROR: " + str(e), file=sys.stderr)
        raise SystemExit(2)


if __name__ == "__main__":
    main()
