"""Offline HTML tables with a searchable, paginated view."""

import html
import json
from collections import Counter
from pathlib import Path


REPORT_PAGE_SIZE = 20
INHERITANCE_LABELS = {
    "vertical_compatible": "Orthologous",
    "hgt_candidate": "HGT",
    "unresolved": "Unknown",
}

TABLE_STYLE = """.report-table{margin:1.2rem 0 2rem}.table-tools,.pagination{display:flex;align-items:center;flex-wrap:wrap;gap:.5rem 1rem}
.table-tools{justify-content:space-between;margin:.65rem 0}.table-tools input,.table-tools select{font:inherit;padding:.3rem .45rem}
.table-filters{display:flex;align-items:center;flex-wrap:wrap;gap:.5rem 1rem}
.table-filters .quick-filter{border:0;background:transparent;color:#974124;font:inherit;font-weight:650;text-decoration:underline;padding:.25rem 0;cursor:pointer}
.table-filters .quick-filter[aria-pressed=true]{color:#64301e;text-decoration-thickness:2px}
.table-tools input[type=search]{width:min(16rem,75vw)}.table-tools input[type=number]{width:4.5em}
.pagination button{border:0;background:transparent;color:#14628f;font:inherit;text-decoration:underline;padding:.25rem 0;cursor:pointer}
.pagination button:disabled{color:#60727c;text-decoration:none;cursor:default}.table-overflow{overflow-x:auto}
.report-table table{width:100%;border-collapse:collapse;background:white}.report-table th,.report-table td{padding:.42rem .55rem;border-bottom:1px solid #d5e1e8;text-align:left;vertical-align:top}
.report-table th{background:#f1f6f8;white-space:nowrap}.report-table td:first-child,.report-table td:nth-child(2){white-space:nowrap}
.report-table [data-classification] td:first-child{font-weight:650;color:#52636e}
.report-table [data-classification=hgt_candidate] td:first-child{color:#974124}
.report-table [data-classification=vertical_compatible] td:first-child{color:#18634f}
.report-table .row-summary{color:#47616d;font-variant-numeric:tabular-nums}.report-table .empty-row{text-align:center;padding:1.2rem}"""


def paginated_table(table_id, headings, rows, *, classifications=None):
    payload = json.dumps(dict(rows=rows, page_size=REPORT_PAGE_SIZE), ensure_ascii=False, allow_nan=False,
                         separators=(",", ":")).replace("<", "\\u003c").replace("&", "\\u0026")
    header = "".join(f'<th scope="col">{html.escape(name)}</th>' for name in headings)
    script = Path(__file__).with_name("report_table.js").read_text(encoding="utf-8")
    filter_control = ""
    quick_filter = ""
    if classifications:
        counts = Counter(row.get("classification") for row in rows)
        options = ''.join(f'<option value="{html.escape(key, quote=True)}">{html.escape(label)} ({counts[key]:,})</option>'
                          for key, label in classifications.items())
        filter_control = ('<label>Prediction <select data-role="classification">'
                          f'<option value="">All ({len(rows):,})</option>{options}</select></label>')
        if "hgt_candidate" in classifications:
            quick_filter = '<button class="quick-filter" type="button" data-role="hgt-only" aria-pressed="false">HGT only</button>'
    return f'''<div class="report-table" data-report-table>
<div class="table-tools"><div class="table-filters">{quick_filter}<label>Search genes <input type="search" data-role="search" placeholder="Gene, ORF ID, or annotation"></label>{filter_control}</div>
<nav class="pagination" aria-label="Gene table pages"><button type="button" data-role="prev">Previous</button>
<label>Page <input type="number" min="1" step="1" data-role="page"></label>
<span data-role="total" aria-hidden="true"></span><button type="button" data-role="next">Next</button></nav>
<span class="row-summary" data-role="summary" aria-live="polite"></span></div>
<div class="table-overflow"><table id="{html.escape(table_id, quote=True)}"><thead><tr>{header}</tr></thead><tbody></tbody></table></div>
<script type="application/json" data-role="data">{payload}</script><script>{script}</script></div>'''
