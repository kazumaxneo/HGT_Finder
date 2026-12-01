"""Offline HTML tables with a searchable, paginated view."""

import html
import json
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
}


def hgt_rbh_note(flags):
    return " · ".join(HGT_RBH_NOTES[flag] for flag in (flags or "").split(";") if flag in HGT_RBH_NOTES)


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
.report-table .row-summary{color:#47616d;font-variant-numeric:tabular-nums}.report-table .empty-row{text-align:center;padding:1.2rem}"""


def paginated_table(table_id, headings, rows, *, classifications=None, unsortable=()):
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
    filter_control = ""
    if classifications:
        counts = Counter(row.get("classification") for row in rows)
        options = ''.join(f'<option value="{html.escape(key, quote=True)}">{html.escape(label)} ({counts[key]:,})</option>'
                          for key, label in classifications.items())
        filter_control = ('<label>Prediction <select data-role="classification">'
                          f'<option value="">All ({len(rows):,})</option>{options}</select></label>')
    return f'''<div class="report-table" data-report-table>
<div class="table-tools"><div class="table-filters">{filter_control}<label>Search genes <input type="search" data-role="search" placeholder="Gene, ORF ID, or annotation"></label></div>
<nav class="pagination" aria-label="Gene table pages"><label>Rows per page <select data-role="page-size">{page_sizes}</select></label>
<button type="button" data-role="prev">Previous</button>
<label>Page <input type="number" min="1" step="1" data-role="page"></label>
<span data-role="total" aria-hidden="true"></span><button type="button" data-role="next">Next</button></nav>
<span class="row-summary" data-role="summary" aria-live="polite"></span></div>
<div class="table-overflow"><table id="{html.escape(table_id, quote=True)}"><thead><tr>{"".join(header)}</tr></thead><tbody></tbody></table></div>
<script type="application/json" data-role="data">{payload}</script><script>{script}</script></div>'''
