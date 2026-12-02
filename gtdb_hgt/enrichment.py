"""Functional annotation import (eggNOG-mapper) and data for the report's enrichment panel.

Enrichment itself runs in the browser so that any gene set chosen in the report, including the current
table filters, can be tested. This module parses eggNOG-mapper output, groups terms by database and
embeds compact per-gene term lists with optional term names.
"""

import html
import json
from pathlib import Path

from .io import open_text

COG_CATEGORIES = {
    "J": "Translation, ribosomal structure and biogenesis", "A": "RNA processing and modification",
    "K": "Transcription", "L": "Replication, recombination and repair",
    "B": "Chromatin structure and dynamics", "D": "Cell cycle control, cell division, chromosome partitioning",
    "Y": "Nuclear structure", "V": "Defense mechanisms", "T": "Signal transduction mechanisms",
    "M": "Cell wall/membrane/envelope biogenesis", "N": "Cell motility", "Z": "Cytoskeleton",
    "W": "Extracellular structures", "U": "Intracellular trafficking, secretion, and vesicular transport",
    "O": "Posttranslational modification, protein turnover, chaperones", "X": "Mobilome: prophages, transposons",
    "C": "Energy production and conversion", "G": "Carbohydrate transport and metabolism",
    "E": "Amino acid transport and metabolism", "F": "Nucleotide transport and metabolism",
    "H": "Coenzyme transport and metabolism", "I": "Lipid transport and metabolism",
    "P": "Inorganic ion transport and metabolism",
    "Q": "Secondary metabolites biosynthesis, transport and catabolism",
    "R": "General function prediction only", "S": "Function unknown",
}
GO_NAMESPACES = {"biological_process": "GO biological process", "molecular_function": "GO molecular function",
                 "cellular_component": "GO cellular component"}
DATABASES = ("GO biological process", "GO molecular function", "GO cellular component", "GO",
             "KEGG pathway", "KEGG module", "KEGG orthology", "COG category", "Pfam", "CAZy")
MIN_TERM_GENES = 2
EMAPPER_COLUMNS = ("COG_category", "Description", "Preferred_name", "GOs", "KEGG_ko", "KEGG_Pathway",
                   "KEGG_Module", "PFAMs", "CAZy")


def split_values(value):
    return [v.strip() for v in (value or "").split(",") if v.strip() and v.strip() != "-"]


def read_emapper(path):
    """Return {query: row} from an eggNOG-mapper .emapper.annotations file (header line starts with #query)."""
    header = None
    rows = {}
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                header = [f.lstrip("#") for f in fields]
                continue
            if header is None:
                raise ValueError(f"{path} lacks the eggNOG-mapper header line beginning with #query")
            row = dict(zip(header, fields))
            rows[row["query"]] = row
    if header is None or "GOs" not in header:
        raise ValueError(f"{path} does not look like eggNOG-mapper annotations (no GOs column)")
    return rows


def read_go_obo(path):
    """Return {GO id: (name, namespace)} from an OBO file; alternative IDs map to the primary term."""
    terms = {}
    current = None
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if line == "[Term]":
                current = {"alt": []}
            elif line.startswith("[") and line.endswith("]"):
                current = None
            elif current is not None and ":" in line:
                key, value = line.split(":", 1)
                value = value.strip()
                if key == "id":
                    current["id"] = value
                elif key == "name":
                    current["name"] = value
                elif key == "namespace":
                    current["namespace"] = value
                elif key == "alt_id":
                    current["alt"].append(value)
                elif key == "is_obsolete" and value == "true":
                    current["obsolete"] = True
            if current is not None and {"id", "name", "namespace"} <= current.keys():
                for go in [current["id"], *current["alt"]]:
                    terms[go] = (current["name"], current["namespace"], current["id"])
    return terms


def read_names(path):
    """Two-column TSV of term ID and name (e.g. KEGG map00010<TAB>Glycolysis / Gluconeogenesis)."""
    names = {}
    with open_text(path) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] and not parts[0].startswith("#"):
                names[parts[0].replace("path:", "").replace("md:", "").replace("ko:", "")] = parts[1]
    return names


def gene_terms(row, go_terms=None):
    """Terms per database for one eggNOG-mapper row."""
    terms = {}
    gos = split_values(row.get("GOs"))
    if go_terms:
        for go in gos:
            if go in go_terms:
                name, namespace, primary = go_terms[go]
                terms.setdefault(GO_NAMESPACES[namespace], set()).add(primary)
    elif gos:
        terms["GO"] = set(gos)
    pathways = {p for p in split_values(row.get("KEGG_Pathway")) if p.startswith("map")}
    if pathways:
        terms["KEGG pathway"] = pathways
    for column, database in (("KEGG_Module", "KEGG module"), ("PFAMs", "Pfam"), ("CAZy", "CAZy")):
        values = set(split_values(row.get(column)))
        if values:
            terms[database] = values
    kos = {k.replace("ko:", "") for k in split_values(row.get("KEGG_ko"))}
    if kos:
        terms["KEGG orthology"] = kos
    cogs = {c for c in (row.get("COG_category") or "").replace("-", "") if c in COG_CATEGORIES}
    if cogs:
        terms["COG category"] = cogs
    return terms


def enrichment_data(annotations, orf_ids, *, go_terms=None, names=None):
    """Compact payload: per database, term list and per-gene term indices for annotated query genes."""
    names = names or {}
    orf_index = {orf: i for i, orf in enumerate(orf_ids)}
    per_db = {}
    for query, row in annotations.items():
        if query not in orf_index:
            continue
        for database, terms in gene_terms(row, go_terms).items():
            per_db.setdefault(database, {})[orf_index[query]] = terms
    databases = []
    for database in DATABASES:
        genes = per_db.get(database)
        if not genes:
            continue
        counts = {}
        for terms in genes.values():
            for term in terms:
                counts[term] = counts.get(term, 0) + 1
        kept = sorted(t for t, n in counts.items() if n >= MIN_TERM_GENES)
        index = {t: i for i, t in enumerate(kept)}

        def name(term):
            if database == "COG category":
                return COG_CATEGORIES[term]
            if database.startswith("GO") and go_terms and term in go_terms:
                return go_terms[term][0]
            return names.get(term, "")

        # Genes whose terms are all too rare stay in the list: they still belong to the annotated background.
        gene_lists = [[g, sorted(index[t] for t in terms if t in index)] for g, terms in sorted(genes.items())]
        if not kept:
            continue
        databases.append(dict(name=database, terms=[[t, name(t)] for t in kept], annotated=len(gene_lists),
                              genes=gene_lists))
    return dict(databases=databases)


def annotation_columns(annotations, orf):
    row = annotations.get(orf) or {}
    cog = "".join(c for c in (row.get("COG_category") or "") if c in COG_CATEGORIES)
    kos = ",".join(k.replace("ko:", "") for k in split_values(row.get("KEGG_ko")))
    name = row.get("Preferred_name") or ""
    description = row.get("Description") or ""
    return dict(eggnog_cog=cog, eggnog_kegg_ko=kos, eggnog_name="" if name == "-" else name,
                eggnog_description="" if description == "-" else description)


def gene_sets(scores, grades, predictions, threshold):
    """Preset gene sets for the enrichment panel, as (key, label, description, orf IDs)."""
    def score(row):
        try:
            return float(row.get("orf_score"))
        except (TypeError, ValueError):
            return None

    strict = 2 * threshold
    sets = [
        ("hgt_all", "All HGT calls", "Standard and limited-support HGT calls",
         [r["orf_id"] for r in scores if grades[r["orf_id"]] == "hgt_candidate"]),
        ("hgt_standard", "HGT, standard call", f"ORF score ≥ {threshold:g} with close and distal taxon support",
         [r["orf_id"] for r in scores if predictions[r["orf_id"]] == "HGT"]),
        ("hgt_high", "HGT, high confidence",
         f"Provisional subset of standard HGT with ORF score ≥ {strict:g}, passing hit quality and no 50% RBH fallback",
         [r["orf_id"] for r in scores if predictions[r["orf_id"]] == "HGT" and (score(r) or 0) >= strict
          and r.get("quality_status") == "pass" and "rbh_50pct_fallback" not in (r.get("flags") or "")]),
        ("hgt_limited", "HGT, limited support", "An outside RBH has the highest bit score, including ties across groups",
         [r["orf_id"] for r in scores if predictions[r["orf_id"]] == "HGT (limited support)"]),
        ("orthologous", "All Orthologous calls", "Vertical-compatible calls, for comparison",
         [r["orf_id"] for r in scores if grades[r["orf_id"]] == "vertical_compatible"]),
        ("unknown", "Unknown", "Unresolved genes, for comparison",
         [r["orf_id"] for r in scores if grades[r["orf_id"]] == "unresolved"]),
    ]
    return sets


def enrichment_panel(functional, scores, grades, predictions, threshold):
    """HTML section with the embedded annotation data and the browser-side enrichment script."""
    orf_ids = [r["orf_id"] for r in scores]
    index = {orf: i for i, orf in enumerate(orf_ids)}
    payload = enrichment_data(functional["annotations"], orf_ids, go_terms=functional.get("go_terms"),
                              names=functional.get("names"))
    if not payload["databases"]:
        return ""
    sets = gene_sets(scores, grades, predictions, threshold)
    payload["orf_ids"] = orf_ids
    payload["labels"] = [r.get("gene") or r["orf_id"] for r in scores]
    payload["sets"] = [dict(key=key, label=label, description=text, genes=[index[o] for o in ids])
                       for key, label, text, ids in sets]
    data = json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    data = data.replace("<", "\\u003c").replace("&", "\\u0026")
    set_options = "".join(f'<option value="{key}" title="{html.escape(text, quote=True)}">'
                          f'{html.escape(label)} ({len(ids):,})</option>' for key, label, text, ids in sets)
    db_options = "".join(f'<option value="{html.escape(d["name"], quote=True)}">{html.escape(d["name"])} '
                         f'({d["annotated"]:,} genes)</option>' for d in payload["databases"])
    definitions = "".join(f"<li><strong>{html.escape(label)}</strong>: {html.escape(text)}</li>"
                          for _, label, text, _ in sets)
    annotated = sum(1 for orf in orf_ids if orf in functional["annotations"])
    source = html.escape(functional.get("source", "eggNOG-mapper"))
    script = Path(__file__).with_name("report_enrichment.js").read_text(encoding="utf-8")
    return f'''<section class="enrichment" data-enrichment aria-labelledby="enrichment-heading">
<h2 id="enrichment-heading">Functional enrichment</h2>
<p>{annotated:,} of {len(orf_ids):,} genes carry {source} annotations. Each term is tested for over-representation in
the selected gene set with a one-sided Fisher exact test against all genes annotated in the same database. The
Benjamini–Hochberg correction includes all terms in the selected background size range, including terms with zero hits in the set.</p>
<details class="inheritance-criteria"><summary>Gene sets</summary><ul>{definitions}
<li><strong>Genes matching the current table filters</strong>: the rows selected by the search box and the filter row above.</li></ul></details>
<div class="controls enrichment-controls"><label>Gene set <select data-role="set">{set_options}</select></label>
<label>Database <select data-role="database">{db_options}</select></label>
<label>Background genes per term, min <input data-role="min" type="number" min="{MIN_TERM_GENES}" value="3"></label>
<label>max <input data-role="max" type="number" min="1" value="500"></label>
<label>FDR ≤ <select data-role="fdr"><option>0.01</option><option selected>0.05</option><option>0.1</option><option>0.25</option><option value="1">1 (all tested)</option></select></label>
<button type="button" data-role="download">Download all tested terms (TSV)</button></div>
<p class="row-summary" data-role="summary" aria-live="polite"></p>
<div class="table-overflow"><table class="enrichment-table"><thead><tr><th>Term</th><th>Name</th><th>In set</th>
<th>Background</th><th>Fold</th><th>P</th><th>FDR</th><th>Genes in set</th></tr></thead><tbody></tbody></table></div>
<script type="application/json" data-role="data">{data}</script><script>{script}</script></section>'''


ENRICHMENT_STYLE = """.enrichment{margin:2rem 0}.enrichment-controls label{display:flex;flex-direction:column;font-size:13px;gap:2px}
.enrichment-controls{align-items:end}.enrichment-controls input[type=number]{width:5em}
.enrichment-table{width:100%;border-collapse:collapse;background:white;font-size:13px}
.enrichment-table th,.enrichment-table td{border:0;border-bottom:1px solid #d5e1e8;padding:.35rem .5rem;text-align:left;vertical-align:top}
.enrichment-table th{background:#f1f6f8;position:static}.enrichment-table td:nth-child(n+3):nth-child(-n+7){white-space:nowrap;font-variant-numeric:tabular-nums}
.enrichment-genes{max-width:32em;color:#47616d}"""


def load_functional(annotations_path, go_obo=None, name_files=()):
    names = {}
    for path in name_files or ():
        names.update(read_names(path))
    functional = dict(annotations=read_emapper(annotations_path), names=names, source="eggNOG-mapper")
    if go_obo:
        functional["go_terms"] = read_go_obo(go_obo)
    with open_text(annotations_path) as handle:
        version = next((line[2:].strip() for line in handle if line.startswith("## emapper-")), None)
    if version:
        functional["source"] = version
    return functional


def run_emapper(query_faa, out_dir, data_dir, *, threads=4, executable="emapper.py"):
    """Run eggNOG-mapper (DIAMOND mode) on the query proteins and return the annotations path."""
    import subprocess
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    subprocess.run([executable, "-i", str(query_faa), "-o", "query", "--output_dir", str(out_dir),
                    "--data_dir", str(data_dir), "--cpu", str(threads), "--itype", "proteins", "-m", "diamond",
                    "--override"], check=True)
    return out_dir / "query.emapper.annotations"
