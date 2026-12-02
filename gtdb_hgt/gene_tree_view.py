"""Lay out a Newick tree and create its standalone HTML view."""

import html
import json
from pathlib import Path
from urllib.parse import quote

from Bio import Phylo

from .io import RANKS
from .report_table import call_title


def gene_tree_layout(tree, unplotted_tips=None):
    terminals = tree.get_terminals()
    depths = tree.depths()
    root_depth = depths[tree.root]
    span = max(depths.values()) - root_depth
    if span == 0:
        depths = tree.depths(unit_branch_lengths=True)
        root_depth = depths[tree.root]
    x_scale = 570 / (max(depths.values()) - root_depth or 1)
    y = {node: 24 + i * 22 for i, node in enumerate(terminals)}
    for node in tree.find_clades(order="postorder"):
        if node.clades:
            y[node] = (y[node.clades[0]] + y[node.clades[-1]]) / 2
    nodes = list(tree.find_clades(order="preorder"))
    index = {node: i for i, node in enumerate(nodes)}
    layout = []
    for node in nodes:
        point = dict(x=round(25 + (depths[node] - root_depth) * x_scale, 2), y=y[node])
        if node.clades:
            point["children"] = [index[child] for child in node.clades]
        else:
            point["tip"] = node.name
        layout.append(point)
    scale = None
    if span > 0:
        length = float(f"{span / 5:.1g}")
        scale = dict(x=round(25 + length * x_scale, 2), label=f"{length:g}")
    return dict(nodes=layout, height=22 * len(terminals) + 50, tips=len(terminals),
                scale=scale, unplotted_tips=unplotted_tips or {})


def write_gene_tree(path, source, entry, back_href):
    layout = entry.get("tree_layout") or gene_tree_layout(Phylo.read(source, "newick"))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    newick = path.with_suffix(".nwk")
    newick.write_bytes(Path(source).read_bytes())
    name = html.escape(entry["gene"] or entry["product"] or entry["orf_id"])
    orf = html.escape(entry["orf_id"])
    view = {key: entry[key] for key in ("query", "focus", "points")}
    payload = json.dumps(dict(view, tree_layout=layout), ensure_ascii=False, allow_nan=False)
    payload = payload.replace("<", "\\u003c").replace("&", "\\u0026")
    hgt_note = entry.get("hgt_note")
    hgt_notes = ""
    if hgt_note:
        coverage = " · 50% RBH fallback" if entry.get("coverage_fallback") else ""
        hgt_notes = f'<p id="hgt-notes">{html.escape(hgt_note + coverage)}</p>'
    script = Path(__file__).with_name("phylogeny_view.js").read_text(encoding="utf-8")
    kind, title, detail = call_title(entry.get("prediction"))
    detail_html = f"<small>{html.escape(detail)}</small>" if detail else ""
    page = f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>{html.escape(title)} · {orf} · Gene tree</title>
<style>body{{font:15px/1.55 system-ui;color:#192c37;margin:28px auto;padding:0 22px;max-width:1260px}}
a{{color:#175976}}h1{{margin-bottom:0}}p{{margin:.5em 0 1em}}#tree-plot{{overflow-x:auto}}
.call-banner{{display:inline-block;margin:0 0 6px;padding:6px 14px;border-radius:6px;font-size:clamp(20px,3vw,28px);font-weight:700;border:2px solid currentColor}}
.call-banner[data-call=hgt]{{color:#974124;background:#fbeee8}}.call-banner[data-call=ortholog]{{color:#18634f;background:#e7f4ef}}
.call-banner[data-call=unknown]{{color:#52636e;background:#eef2f4}}.call-banner small{{font-size:.62em;font-weight:600;margin-left:.5em}}</style>
<main><p><a href="{html.escape(back_href, quote=True)}">Back to comparison</a></p>
<p id="call-banner" class="call-banner" data-call="{kind}">{html.escape(title)}{detail_html}</p>
<h1>{name}</h1><p>{orf} · Gene tree · {layout["tips"]} tips</p>
<p id="prediction"><strong>Prediction</strong> · {html.escape(entry.get("prediction", "Unknown"))}</p>
{hgt_notes}
<p><a href="{quote(newick.name)}" download>Download Newick</a></p>
<label>Color by <select id="rank"></select></label>
<p id="branch-key"></p><div id="tree-plot"></div></main>
<script>{script}</script>
<script>
const entry = {payload};
const ranks = {json.dumps(RANKS)};
const rank = document.getElementById('rank');
for (const name of ranks.slice(1)) rank.add(new Option(phylogenyView.rankNames[name], name));
const requested = new URLSearchParams(location.search).get('rank');
rank.value = ranks.slice(1).includes(requested) ? requested : 'genus';
document.getElementById('branch-key').textContent = phylogenyView.treeNote(entry.tree_layout);
function drawTree() {{
  document.getElementById('tree-plot').innerHTML = phylogenyView.treeSvg(entry, ranks.indexOf(rank.value), entry.focus);
}}
rank.onchange = drawTree;
drawTree();
</script></html>'''
    path.write_text(page, encoding="utf-8")
    return layout
