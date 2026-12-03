"""Offline HTML tables with a searchable, paginated view."""

import html
import json
import re
from collections import Counter
from pathlib import Path


REPORT_PAGE_SIZE = 20
REPORT_PAGE_SIZES = (10, 20, 50, 100, 1000)
INHERITANCE_LABELS = {
    "vertical_compatible": "Orthologous",
    "hgt_candidate": "HGT",
    "unresolved": "Unknown",
}

HGT_RBH_NOTES = {
    "hgt_outside_top_rbh": "Best RBH is outside the close group",
    "hgt_cross_group_top_tie": "Close and outside RBHs tie for the highest bit score",
    "hgt_single_species_top_outside_taxon": "Top outside taxon supported by one species",
    "broadly_conserved_short_rbh": "Short protein with near-identical best hits across multiple genera",
}


def hgt_rbh_note(flags):
    return " · ".join(HGT_RBH_NOTES[flag] for flag in (flags or "").split(";") if flag in HGT_RBH_NOTES)


def call_title(prediction):
    """Banner for plot and tree pages: (kind, title, detail) from a prediction label."""
    label = prediction or "Unknown"
    match = re.search(r"\(([^)]*)\)\s*$", label)
    detail = match.group(1) if match else ""
    if label.startswith("HGT"):
        return "hgt", "HGT candidate", detail
    if label.startswith("Orthologous"):
        return "ortholog", "Ortholog candidate", detail
    return "unknown", "Unknown (unresolved)", ""


def prediction_label(call, hgt_support="", flags=""):
    if call == "hgt_candidate" and hgt_support == "limited":
        return "HGT (limited support)"
    if call == "vertical_compatible":
        evidence = set((flags or "").split(";"))
        labels = [label for flag, label in (("orthology_low_coverage", "low coverage"),
                                            ("orthology_narrow_margin", "narrow margin")) if flag in evidence]
        if labels:
            return f"Orthologous ({', '.join(labels)})"
    return INHERITANCE_LABELS.get(call, "Unknown")


TABLE_STYLE = """.report-table{margin:1.2rem 0 2rem}.table-tools,.pagination{display:flex;align-items:center;flex-wrap:wrap;gap:.5rem 1rem}
.table-tools{justify-content:space-between;margin:.65rem 0}.table-tools input,.table-tools select{font:inherit;padding:.3rem .45rem}
.table-filters{display:flex;align-items:center;flex-wrap:wrap;gap:.5rem 1rem}
.table-tools input[type=search]{width:min(16rem,75vw)}.table-tools input[type=number]{width:4.5em}
.pagination button{border:0;background:transparent;color:#14628f;font:inherit;text-decoration:underline;padding:.25rem 0;cursor:pointer}
.pagination button:disabled{color:#60727c;text-decoration:none;cursor:default}.table-overflow{overflow-x:auto}
.report-table table{width:100%;border-collapse:collapse;background:white}.report-table th,.report-table td{padding:.42rem .55rem;border-bottom:1px solid #d5e1e8;text-align:left;vertical-align:top}
.report-table th{background:#f1f6f8;white-space:nowrap}.report-table td:first-child,.report-table td:nth-child(2){white-space:nowrap}
.report-table .column-sort{border:0;background:transparent;color:inherit;font:inherit;font-weight:inherit;padding:0;cursor:pointer}
.report-table .column-sort:hover{text-decoration:underline}.report-table .column-sort span{color:#537582;margin-left:.25em}
.report-table [data-classification] td:first-child{font-weight:650;color:#52636e}
.report-table [data-classification=hgt_candidate] td:first-child{color:#974124}
.report-table [data-classification=vertical_compatible] td:first-child{color:#18634f}
.report-table .row-summary{color:#47616d;font-variant-numeric:tabular-nums}.report-table .empty-row{text-align:center;padding:1.2rem}
.report-table .column-filters th{background:#f8fbfc;padding:.3rem .4rem;font-weight:400;vertical-align:middle}
.report-table .column-filters input,.report-table .column-filters select{box-sizing:border-box;width:100%;min-width:6.5em;max-width:16em;font:inherit;font-size:.92em;padding:.2rem .3rem}
.report-table .column-filters [data-active]{background:#fff6d6;border-color:#c99a1c}
.report-table .column-filters [aria-invalid=true]{outline:2px solid #b3261e;background:#fdecea}
.report-table .filter-help{margin:.1rem 0 .5rem;color:#47616d;font-size:.92em}.report-table .filter-help code{background:#eef4f7;padding:0 .2em}
.report-table .clear-filters{font:inherit;padding:.3rem .6rem;cursor:pointer}.report-table .clear-filters:disabled{cursor:default}
.report-table .table-sort{display:inline-flex;align-items:center;gap:.4rem;flex-wrap:wrap}.report-table .table-sort select{max-width:20em}
.report-table tbody tr[data-selected] td{background:#e6f1f8}"""


MISSING_VALUES = frozenset(("", "NA", "—", "-"))
SELECT_LIMIT = 20
SUGGESTION_LIMIT = 300
TRAILING_NUMBER = re.compile(r"\s+[-+]?\d+(?:\.\d+)?$")


def filter_tag(part):
    """Group per-gene notes such as "query self 0.812" under one filter value."""
    return TRAILING_NUMBER.sub("", part.strip())


def option(value, label, count, selected=False):
    return (f'<option value="{html.escape(value, quote=True)}"{" selected" if selected else ""}>'
            f'{html.escape(label)} ({count:,})</option>')


def prediction_options(rows, classifications):
    labels = {key: Counter() for key in classifications}
    for row in rows:
        labels.setdefault(row.get("classification"), Counter())[row["cells"][0]] += 1
    parts = [f'<option value="">All ({len(rows):,})</option>']
    for key, base in classifications.items():
        found = labels.get(key, Counter())
        total = sum(found.values())
        if not found or set(found) == {base}:
            parts.append(option(key, base, total))
            continue
        ordered = sorted(found, key=lambda label: (label != base, -found[label], label))
        parts.append(f'<optgroup label="{html.escape(base, quote=True)}">' + option(key, f"All {base}", total)
                     + "".join(option("=" + label, label, found[label]) for label in ordered) + '</optgroup>')
    return "".join(parts)


def column_filters(table_id, headings, rows, *, classifications=None, unfilterable=(), multi_value=None):
    """Choose a filter control for each column and attach per-row tags for multi-value columns."""
    multi_value = multi_value or {}
    controls = []
    for i, name in enumerate(headings):
        label = html.escape(f"Filter {name}", quote=True)
        common = f'data-filter-column="{i}" aria-label="{label}" title="{label}"'
        if i in unfilterable:
            controls.append('<th></th>')
            continue
        if i == 0 and classifications:
            controls.append(f'<th><select {common} data-filter-type="select" data-role="classification">'
                            f'{prediction_options(rows, classifications)}</select></th>')
            continue
        cells = [row["cells"][i] for row in rows]
        if i in multi_value:
            tags = Counter()
            untagged = 0
            for row in rows:
                found = list(dict.fromkeys(filter_tag(part) for part in row["cells"][i].split(multi_value[i])
                                           if part.strip()))
                if found:
                    row.setdefault("tags", {})[str(i)] = found
                    tags.update(found)
                else:
                    untagged += 1
            options = (f'<option value="">All ({len(rows):,})</option>' + option("@none", "(none)", untagged)
                       + "".join(option(tag, tag, tags[tag]) for tag in sorted(tags, key=lambda t: (-tags[t], t))))
            controls.append(f'<th><select {common} data-filter-type="tags">{options}</select></th>')
            continue
        present = [row for row, cell in zip(rows, cells) if cell not in MISSING_VALUES]
        if present and all(isinstance((row.get("sort_values") or {}).get(i), (int, float))
                           and not isinstance(row["sort_values"][i], bool) for row in present):
            controls.append(f'<th><input type="text" inputmode="decimal" autocomplete="off" {common} '
                            'data-filter-type="number" placeholder="&gt;=, &lt;, a-b"></th>')
            continue
        counts = Counter(cells)
        if len(counts) <= SELECT_LIMIT and len(counts) < len(rows):
            options = f'<option value="">All ({len(rows):,})</option>' + "".join(
                option("=" + value, value or "(blank)", counts[value])
                for value in sorted(counts, key=lambda v: (-counts[v], v)))
            controls.append(f'<th><select {common} data-filter-type="select">{options}</select></th>')
            continue
        suggestions = ""
        values = sorted(value for value in counts if value not in MISSING_VALUES)
        list_attr = ""
        if len(values) <= SUGGESTION_LIMIT:
            list_id = html.escape(f"{table_id}-filter-{i}", quote=True)
            list_attr = f' list="{list_id}"'
            suggestions = f'<datalist id="{list_id}">' + "".join(
                f'<option value="{html.escape(value, quote=True)}"></option>' for value in values) + '</datalist>'
        controls.append(f'<th><input type="search" autocomplete="off" {common}{list_attr} data-filter-type="text" '
                        f'placeholder="contains…">{suggestions}</th>')
    return controls


def sort_control(headings, unsortable, extra_sorts):
    options = ['<option value="">Table order</option>']
    options += [f'<option value="{i}">{html.escape(name)}</option>' for i, name in enumerate(headings)
                if i not in unsortable]
    options += [f'<option value="{html.escape(key, quote=True)}">{html.escape(label)}</option>'
                for label, key in extra_sorts]
    return ('<span class="table-sort"><label>Sort by <select data-role="sort-column">' + "".join(options)
            + '</select></label> <select data-role="sort-order" aria-label="Sort order">'
              '<option value="desc">High → low</option><option value="asc">Low → high</option></select></span>')


def paginated_table(table_id, headings, rows, *, classifications=None, unsortable=(), unfilterable=(),
                    multi_value=None, extra_sorts=()):
    filters = column_filters(table_id, headings, rows, classifications=classifications, unfilterable=unfilterable,
                             multi_value=multi_value)
    payload = json.dumps(dict(rows=rows, page_size=REPORT_PAGE_SIZE), ensure_ascii=False, allow_nan=False,
                         separators=(",", ":")).replace("<", "\\u003c").replace("&", "\\u0026")
    header = []
    for i, name in enumerate(headings):
        label = html.escape(name)
        if i not in unsortable:
            label = f'<button class="column-sort" type="button" data-sort-column="{i}">{label}<span aria-hidden="true"></span></button>'
        header.append(f'<th scope="col">{label}</th>')
    script = Path(__file__).with_name("report_table.js").read_text(encoding="utf-8")
    page_sizes = "".join(f'<option value="{size}"{" selected" if size == REPORT_PAGE_SIZE else ""}>{size:,}</option>'
                         for size in REPORT_PAGE_SIZES)
    table_id = html.escape(table_id, quote=True)
    return f'''<div class="report-table" data-report-table>
<div class="table-tools"><div class="table-filters"><label>Search genes <input type="search" data-role="search" placeholder="Gene, ORF ID, or annotation"></label>
{sort_control(headings, unsortable, extra_sorts)}
<button type="button" class="clear-filters" data-role="clear-filters" disabled>Clear filters</button></div>
<nav class="pagination" aria-label="Gene table pages"><label>Rows per page <select data-role="page-size">{page_sizes}</select></label>
<button type="button" data-role="prev">Previous</button>
<label>Page <input type="number" min="1" step="1" data-role="page"></label>
<span data-role="total" aria-hidden="true"></span><button type="button" data-role="next">Next</button></nav>
<span class="row-summary" data-role="summary" aria-live="polite"></span></div>
<p class="filter-help">Filter each column in the row below the headings. Text: part of a value, <code>=value</code> for an exact
value, <code>!value</code> to exclude, <code>=</code> for blank cells. Numbers: <code>0.15</code>, <code>&gt;=0.15</code>,
<code>&lt;0</code> or <code>0.1-0.3</code>. Rows must satisfy every filter.</p>
<div class="table-overflow"><table id="{table_id}"><thead><tr>{"".join(header)}</tr>
<tr class="column-filters">{"".join(filters)}</tr></thead><tbody></tbody></table></div>
<script type="application/json" data-role="data">{payload}</script><script>{script}</script></div>'''
