"""Render a saved gene phylogeny as a standalone, offline HTML figure."""

import html
from pathlib import Path
from urllib.parse import quote

from Bio import Phylo


def write_gene_tree(path, source, entry, back_href):
    tree = Phylo.read(source, "newick")
    name = entry["gene"] or entry["product"] or entry["orf_id"]
    query, focus = entry["query"], entry.get("focus")
    labels = {}
    for point in entry["points"]:
        species = point["taxonomy"][-1].removeprefix("s__")
        labels[point["tip"]] = f'{species} [{point["tip"]}]' if species else point["tip"]
    terminals = tree.get_terminals()
    depths = tree.depths()
    root_depth = depths[tree.root]
    span = max(depths.values()) - root_depth
    scale_note = "Branch lengths are measured in substitutions per site."
    if span == 0:
        depths = tree.depths(unit_branch_lengths=True)
        root_depth = depths[tree.root]
        scale_note = "All branch lengths are zero. Branches are spaced by topology."
    x_scale = 570 / (max(depths.values()) - root_depth or 1)
    y = {node: 24 + i * 22 for i, node in enumerate(terminals)}
    for node in tree.find_clades(order="postorder"):
        if node.clades:
            y[node] = (y[node.clades[0]] + y[node.clades[-1]]) / 2
    x = {node: 25 + (depth - root_depth) * x_scale for node, depth in depths.items()}
    branches = []
    tips = []
    for node in tree.find_clades(order="preorder"):
        if node.clades:
            branches.append(f'M{x[node]:.2f},{y[node.clades[0]]:.2f}V{y[node.clades[-1]]:.2f}')
            branches.extend(f'M{x[node]:.2f},{y[c]:.2f}H{x[c]:.2f}' for c in node.clades)
            continue
        tip = node.name
        label = labels.get(tip, tip)
        role = "query" if tip == query else "reference" if tip == focus else ""
        if tip == query:
            label += " · Query"
        elif tip == focus:
            label += " · Highlighted reference"
        tips.append(f'<text x="{x[node] + 8:.2f}" y="{y[node]:.2f}" class="{role}">{html.escape(label)}</text>')
    height = 22 * len(terminals) + 50
    width = max(1020, 800 + 8 * max(len(label) for label in labels.values()))
    scale = ""
    if span > 0:
        scale_length = float(f"{span / 5:.1g}")
        right = 25 + scale_length * x_scale
        scale = (f'<path d="M25,{height - 14}H{right:.2f}" stroke="#273d47"/>'
                 f'<text x="{right + 8:.2f}" y="{height - 14}">{scale_length:g}</text>')
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    newick = path.with_suffix(".nwk")
    newick.write_bytes(Path(source).read_bytes())
    page = f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>{html.escape(entry["orf_id"])} · Gene tree</title>
<style>body{{font:15px/1.55 system-ui;color:#192c37;margin:28px auto;padding:0 22px;max-width:1260px}}
a{{color:#175976}}h1{{margin-bottom:0}}p{{margin:.5em 0 1em}}.tree{{overflow-x:auto;border-top:1px solid #d0dce2}}
svg{{display:block}}svg text{{dominant-baseline:middle;fill:#273d47;font:14px system-ui}}
svg .query{{fill:#974124;font-weight:700}}svg .reference{{fill:#14628f;font-weight:700}}</style>
<main><p><a href="{html.escape(back_href, quote=True)}">Back to comparison</a></p>
<h1>{html.escape(name)}</h1><p>{html.escape(entry["orf_id"])} · Gene tree · {len(terminals)} tips</p>
<p><a href="{quote(newick.name)}" download>Download Newick</a></p><p>{scale_note}</p>
<div class="tree"><svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}"
viewBox="0 0 {width} {height}" role="img" aria-label="Gene phylogeny with branch lengths">
<path d="{' '.join(branches)}" stroke="#627783" stroke-width="1.2" fill="none"/>
{''.join(tips)}{scale}</svg></div></main></html>'''
    path.write_text(page, encoding="utf-8")
