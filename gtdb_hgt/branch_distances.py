"""Compare query-to-tip distances from saved species and gene trees."""

from __future__ import annotations

import csv
import html
import json
import math
import re
from os.path import relpath
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote

from Bio import Phylo

from .core import normalize_bitscore
from .gene_tree_view import gene_tree_layout, write_gene_tree
from .io import RANKS, canonical_accession, digest, lineage
from .report_table import INHERITANCE_LABELS, REPORT_PAGE_SIZE, TABLE_STYLE, hgt_rbh_note, paginated_table, prediction_label

ORFS_PER_PAGE = 100


def read_tree(path):
    tree = Phylo.read(path, "newick")
    tips = {}
    for node in tree.get_terminals():
        if not node.name or node.name in tips:
            raise ValueError(f"{path}: every tree tip must have a unique, nonempty name")
        tips[node.name] = node
    for node in tree.find_clades():
        if node is tree.root:
            continue
        size = node.branch_length
        if size is None or not math.isfinite(size) or size < 0:
            raise ValueError(f"{path}: branch lengths must be finite, nonnegative numbers")
    return tree, tips


def distances_from_query(tree, tips, query):
    if query not in tips:
        raise ValueError(f"Query tip {query!r} is missing")
    path = set(tree.get_path(tips[query]))
    distances = {tree.root: sum(node.branch_length for node in path)}
    for node in tree.find_clades(order="preorder"):
        for child in node.clades:
            increment = -child.branch_length if child in path else child.branch_length
            distances[child] = max(0.0, distances[node] + increment)
    return {label: 0.0 if label == query else distances[node] for label, node in tips.items()}


def read_tips(path, orf, taxonomies):
    metadata, queries = {}, set()
    if not path.is_file():
        return metadata, queries
    with path.open(encoding="utf-8-sig", newline="") as handle:
        records = csv.DictReader(handle, delimiter="\t")
        if not records.fieldnames or not ({"tip_id", "a"} & set(records.fieldnames)):
            raise ValueError(f"{path}: tips.tsv needs tip_id (or a for earlier HGT analyses)")
        for row in records:
            tip = (row.get("tip_id") or row.get("a") or "").strip()
            if not tip or tip in metadata:
                raise ValueError(f"{path}: duplicate or empty tip ID {tip!r}")
            genome = (row.get("genome_id") or row.get("genome") or tip).strip()
            tax = (row.get("gtdb_taxonomy") or row.get("taxonomy") or "").strip()
            taxa = lineage(tax) if tax else taxonomies.get(canonical_accession(genome), {})
            value = row.get("bitscore") or row.get("bits") or ""
            try:
                score = float(value)
            except ValueError:
                score = 0.0
            bitscore = score if math.isfinite(score) and score > 0 else None
            try:
                value = float(row.get("pident") or row.get("identity") or "")
            except ValueError:
                value = math.nan
            identity = value if 0 <= value <= 100 else None
            metadata[tip] = (genome, taxa, bitscore, identity)
            if (row.get("role") or "").strip().lower() == "query" or row.get("subject") == orf:
                queries.add(tip)
    return metadata, queries


def nearest_gene_reference(points, query):
    return min((point for point in points if point["tip"] != query),
               key=lambda point: (point["gene"], point["tip"]))["tip"]


def find_gene_tree(folder):
    return next((folder / name for name in ("gene.nwk", "full.fasttree.nwk")
                 if (folder / name).is_file()), None)


def has_plot_input(folder):
    return find_gene_tree(folder) is not None or (folder / "tips.tsv").is_file()


def read_pair(folder, shared_host, query_tip, focus, taxonomies, labels):
    orf = folder.name
    gene_path = find_gene_tree(folder)
    if shared_host:
        host, host_tips, host_hash, host_cache = shared_host
    else:
        host_path = next((folder / name for name in ("host.nwk", "full.host.nwk")
                          if (folder / name).is_file()), None)
        if host_path is None:
            raise ValueError(f"{orf}: host.nwk or full.host.nwk is missing")
        host, host_tips = read_tree(host_path)
        host_hash, host_cache = digest(host_path), {}
    tip_path = folder / "tips.tsv"
    metadata, candidates = read_tips(tip_path, orf, taxonomies)
    gene, gene_tips = read_tree(gene_path) if gene_path else (None, {})
    shared = host_tips.keys() & (gene_tips if gene is not None else metadata).keys()
    if not query_tip and not candidates and orf in shared:
        candidates.add(orf)
    if not query_tip and len(candidates) != 1:
        raise ValueError(f"{orf}: identify the query with role=query in tips.tsv or --query-tip")
    query = query_tip or next(iter(candidates))
    if gene is None:
        shared = {tip for tip in shared if tip == query or metadata[tip][3] is not None}
    if query not in shared:
        raise ValueError(f"{orf}: query tip {query!r} is missing from the host tree, gene tree or saved hits")
    if len(shared) < 2 and gene is not None:
        raise ValueError(f"{orf}: no reference tips can be plotted")
    query_only = len(shared) == 1
    if focus is not None and (focus not in shared or focus == query):
        raise ValueError(f"{orf}: focal tip {focus!r} must be a shared reference tip")
    if query not in host_cache:
        host_cache.clear()
        host_cache[query] = distances_from_query(host, host_tips, query)
    x = host_cache[query]
    y = distances_from_query(gene, gene_tips, query) if gene is not None else {}
    label = labels.get(orf, {})
    try:
        self_bitscore = float(label.get("self_bitscore") or 0)
    except ValueError:
        self_bitscore = 0

    def tip_data(tip):
        genome, tax, bitscore, identity = metadata.get(tip, (tip, taxonomies.get(canonical_accession(tip), {}), None, None))
        return dict(tip=tip, genome=genome, taxonomy=[tax.get(rank, "") for rank in RANKS],
                    bitscore=bitscore, pident=identity,
                    normalized_bitscore=normalize_bitscore(bitscore, self_bitscore))

    points = [dict(tip_data(tip), host=x[tip], gene=y.get(tip)) for tip in sorted(shared)]
    focus_source = None if query_only else "manual"
    if focus is None and not query_only:
        if gene is not None:
            focus_source = "nearest_gene_distance"
            focus = nearest_gene_reference(points, query)
        else:
            focus_source = "nearest_blastp_distance"
            focus = min((p for p in points if p["tip"] != query), key=lambda p: (-p["pident"], p["tip"]))["tip"]
    entry = dict(orf_id=orf, gene=label.get("gene", ""), product=label.get("product", ""),
                 prediction=prediction_label(label.get("inheritance_call"), label.get("hgt_support"), label.get("flags")),
                 hgt_note=hgt_rbh_note(label.get("flags")),
                 coverage_fallback="rbh_50pct_fallback" in (label.get("flags") or "").split(";"),
                 is_transposon=label.get("is_transposon", ""), phage=label.get("phage", ""),
                 query=query, query_only=query_only, focus=focus, focus_source=focus_source, points=points,
                 host_tips=len(host_tips), gene_tips=len(gene_tips),
                 host_sha256=host_hash, gene_sha256=digest(gene_path) if gene_path else None,
                 tips_sha256=digest(tip_path) if tip_path.is_file() else None)
    if gene is not None:
        unplotted = {tip: tip_data(tip) for tip in sorted(gene_tips.keys() - shared)}
        entry["tree_layout"] = gene_tree_layout(gene, unplotted)
    return entry


def parse_focal_points(values):
    result = {}
    for value in values or ():
        orf, _, tip = value.partition("=")
        if not orf or not tip or orf in result:
            raise ValueError("Use --focus ORF=TIP once per ORF")
        result[orf] = tip
    return result


def plot_branch_distances(root, out, *, host_tree=None, query_tip=None, orfs=None,
                          focus=None, taxonomies=None, labels=None, status_href=None, input_orfs=None,
                          main_report=None):
    """Render all saved tree pairs by default; a selection can be given by ORF ID."""
    root, out = Path(root), Path(out)
    if out.exists() and any(out.iterdir()):
        raise ValueError("Branch distance output must be empty")
    if not root.is_dir():
        raise ValueError(f"Phylogeny directory does not exist: {root}")
    focus, taxonomies, labels = focus or {}, taxonomies or {}, labels or {}
    files = [p for p in sorted(root.iterdir()) if p.is_dir() and has_plot_input(p)]
    folders = {p.name: p for p in files}
    selected = list(dict.fromkeys(orfs or folders))
    if not selected or set(selected) - folders.keys():
        missing = sorted(set(selected) - folders.keys())
        raise ValueError(f"No tree or BLASTP plot input found for {', '.join(missing) or root}")
    if set(focus) - set(selected):
        raise ValueError("Each --focus ORF must be included in the plot selection")
    shared_host = (*read_tree(host_tree), digest(Path(host_tree)), {}) if host_tree else None
    main_href = Path(relpath(main_report, out)).as_posix() if main_report is not None else None
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent) as tmp:
        staged = Path(tmp) / "plots"
        summary = write_plot_pages(staged, selected, folders, shared_host, query_tip, focus, taxonomies, labels,
                                   status_href, input_orfs, main_href)
        if out.is_dir():
            out.rmdir()
        staged.rename(out)
    return summary


def write_plot_pages(out, selected, folders, shared_host, query_tip, focus, taxonomies, labels,
                     status_href, input_orfs, main_href):
    out.mkdir()
    paged = len(selected) > min(ORFS_PER_PAGE, REPORT_PAGE_SIZE)
    if paged:
        (out / "pages").mkdir()
    summary = dict(orfs=len(selected), orf_ids=selected, shared_reference_tips=0)
    pages, tree_pages = {}, {}
    blastp_only = []
    query_only = []
    status_link = ''
    if status_href:
        status_link = f'<p><a href="{html.escape(status_href, quote=True)}">Plot status for all ORFs (TSV)</a></p>'
    back_href = f"../{main_href or 'index.html'}" if paged else main_href
    with (out / "branch_distances.json").open("w", encoding="utf-8") as detail:
        detail.write('{"ranks": ' + json.dumps(RANKS) + ', "entries": [\n')
        for offset in range(0, len(selected), ORFS_PER_PAGE):
            subset = selected[offset:offset + ORFS_PER_PAGE]
            entries = [read_pair(folders[orf], shared_host, query_tip, focus.get(orf), taxonomies, labels)
                       for orf in subset]
            path = f"pages/{offset // ORFS_PER_PAGE + 1:03d}.html" if paged else "index.html"
            for index, entry in enumerate(entries, start=offset + 1):
                orf = entry["orf_id"]
                if "tree_layout" not in entry:
                    (query_only if entry["query_only"] else blastp_only).append(orf)
                    continue
                tree_page = f"gene_trees/{index:05d}.html"
                tree_pages[orf] = tree_page
                entry["tree_page"] = ("../" if paged else "") + tree_page
                write_gene_tree(out / tree_page, find_gene_tree(folders[orf]), entry,
                                f"../{path}?orf={quote(orf, safe='')}")
            summary["shared_reference_tips"] += sum(len(entry["points"]) - 1 for entry in entries)
            if offset:
                detail.write(',\n')
            detail.write(',\n'.join(json.dumps(entry, ensure_ascii=False, allow_nan=False) for entry in entries))
            if paged:
                pages.update(dict.fromkeys(subset, path))
            write_plot_page(out / path, entries, "" if paged else status_link, main_href=back_href)
        if paged:
            summary["orf_pages"] = pages
        if tree_pages:
            summary["orf_tree_pages"] = tree_pages
        if blastp_only:
            summary["blastp_only_orf_ids"] = blastp_only
        if query_only:
            summary["query_only_orf_ids"] = query_only
        detail.write('],\n' + json.dumps(summary, ensure_ascii=False)[1:] + '\n')
    if paged:
        write_plot_index(out / "index.html", selected, pages, labels, status_href, input_orfs,
                         tree_pages=tree_pages, blastp_only_orfs=blastp_only)
    return summary


def write_plot_page(path, entries, nav="", *, main_href=None):
    template = Path(__file__).with_name("branch_distances.html").read_text(encoding="utf-8")
    js = Path(__file__).with_name("branch_distances.js").read_text(encoding="utf-8")
    tree_js = Path(__file__).with_name("phylogeny_view.js").read_text(encoding="utf-8")
    payload = json.dumps(dict(ranks=RANKS, entries=entries), ensure_ascii=False, allow_nan=False)
    payload = payload.replace("<", "\\u003c").replace("&", "\\u0026")
    if main_href:
        nav = f'<p><a href="{html.escape(main_href, quote=True)}">Back to main page</a></p>' + nav
    replacements = {"DATA": f"const payload = {payload};", "SCRIPT": js, "TREE": tree_js, "NAV": nav}
    page = re.sub(r"/\* (DATA|SCRIPT|TREE|NAV) \*/", lambda match: replacements[match[1]], template)
    path.write_text(page, encoding="utf-8")


def write_plot_index(path, orfs, pages, labels, status_href=None, input_orfs=None, *,
                     tree_pages=None, blastp_only_orfs=()):
    rows = []
    blastp_only_orfs = set(blastp_only_orfs)
    for orf in orfs:
        label = labels.get(orf, {})
        gene, product = label.get("gene") or "", label.get("product") or ""
        link = f"{pages[orf]}?orf={quote(orf, safe='')}"
        call = label.get("inheritance_call")
        grade = call if call in INHERITANCE_LABELS else "unresolved"
        links = [["BLASTP p-distance", link + "&metric=blastp"]] if orf in blastp_only_orfs else [["Branch lengths", link]]
        if orf in (tree_pages or {}):
            links.append(["Gene tree", link + "#inline-tree"])
        prediction = prediction_label(grade, label.get("hgt_support"), label.get("flags"))
        rows.append(dict(id=orf, classification=grade, cells=[prediction, orf, gene or "—", product, ""],
                         links={4: links}))
    summary = f"{len(orfs):,} genes with distance plots"
    if input_orfs is not None:
        summary += f" · {input_orfs:,} genes screened"
    status_link = (f'<p><a href="{html.escape(status_href, quote=True)}">Plot status for all ORFs (TSV)</a></p>'
                   if status_href else '')
    table = paginated_table("orfs", ["Prediction", "ORF ID", "Gene", "Annotation", "Plot"], rows,
                            classifications=INHERITANCE_LABELS, unsortable=(4,), unfilterable=(4,))
    page = f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>Branch lengths by gene</title><style>body{{font:15px/1.6 system-ui;color:#192c37;max-width:1050px;margin:32px auto;padding:0 18px}}
a{{color:#175976}}.report-table td:last-child{{white-space:nowrap}}{TABLE_STYLE}</style>
<main><h1>Branch lengths by gene</h1><p>{summary}</p>{status_link}{table}</main></html>'''
    path.write_text(page, encoding="utf-8")
