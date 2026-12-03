"""Standalone local HTML: no CDN, remote assets, telemetry or uploads."""
import csv
import html
import json
from pathlib import Path
from urllib.parse import quote

from . import __version__
from .core import ORTHOLOGOUS_MARGIN, inheritance_call
from .enrichment import ENRICHMENT_STYLE, annotation_columns, enrichment_panel
from .gene_context import hgt_neighbours
from .report_table import HGT_RBH_NOTES, INHERITANCE_LABELS, TABLE_STYLE, paginated_table, prediction_label

CONTEXT_COLUMNS = (
    ("mobile_distance_bp", "Nearest IS / phage (bp)", "int"),
    ("trna_distance_bp", "Nearest tRNA (bp)", "int"),
    ("hgt_neighbours", "HGT calls within ±5 genes", "int"),
    ("gene_gc", "Gene GC (%)", "pct"),
    ("gc_delta", "ΔGC vs CDS mean (pt)", "signed"),
    ("gc3_delta", "ΔGC3 vs CDS mean (pt)", "signed"),
    ("cai", "CAI", "f3"),
)


def context_number(value):
    if value is None or value == "":
        return None
    number = float(value)
    return int(number) if number.is_integer() and not isinstance(value, float) else number


def format_context(value, style):
    if value is None:
        return "NA"
    if style == "int":
        return f"{int(value):,}"
    if style == "pct":
        return f"{value:.1f}"
    if style == "signed":
        return f"{value:+.1f}"
    return f"{value:.3f}"


def write_report(path: Path, scores, regions, manifest, *, composition=None, functional=None):
    parameters = manifest["parameters"]
    adaptive = parameters.get("score_method") == "adaptive"
    distal_top_hit = parameters.get("distal_score") == "top-hit"
    scored_species_fields = {}
    fields = ["orf_id", "gene", "product", "contig", "start", "end", "orf_score", "window_score",
              "window_valid_orfs", "close_hit_species", "donor_species", "donor_label",
              "top_hit_pident", "top_hit_qcov", "top_hit_scov", "quality_status"]
    headings = ["Prediction", "ORF ID", "Gene", "Annotation", "Contig", "Start", "End", "ORF score", "Moving average",
                "ORFs in window", "Close hit species", "Candidate taxon species", "Candidate taxon",
                "Top hit identity (%)", "Query coverage", "Subject coverage", "Quality status"]
    rows = []
    distances = manifest.get("branch_distances", {})
    plotted_orfs = set(distances.get("orf_ids", []))
    blastp_only = set(distances.get("blastp_only_orf_ids", []))
    tree_pages = distances.get("orf_tree_pages", {})
    tree_status = {}
    status_path = path.parent / distances["status_tsv"] if distances.get("status_tsv") else None
    if status_path and status_path.is_file():
        with status_path.open(encoding="utf-8", newline="") as handle:
            tree_status = {row["orf_id"]: row.get("status", "") for row in csv.DictReader(handle, delimiter="\t")}
    distributions = manifest.get("hit_distributions", {})
    distributed_orfs = set(distributions.get("orf_ids", []))
    if adaptive:
        fields[9] = "close_scored_species"
        headings[10] = "Close used / valid"
        scored_species_fields["close_scored_species"] = "close_hit_species"
    else:
        del fields[9]
        del headings[10]
    if adaptive or distal_top_hit:
        index = fields.index("donor_species")
        fields[index] = "donor_scored_species"
        headings[index + 1] = "Distal used / valid"
        scored_species_fields["donor_scored_species"] = "donor_species"
    threshold = parameters["threshold"]
    min_close = parameters.get("min_close_species", 3)
    narrow_margin = parameters.get("orthology_narrow_margin_rbh")
    normalized = any("close_normalized_bitscore" in r for r in scores)
    mobile = manifest.get("mobile_annotations")
    if normalized:
        fields.append("normalized_bitscores")
        headings.append("Normalized bit score (close / distal)")
    fields.append("flags")
    headings.append("Flags")
    mobile_fields = ("is_transposon", "phage") if mobile else ()
    if mobile:
        fields[3:3] = mobile_fields
        headings[4:4] = ("IS / transposon", "Phage evidence")
    hit_columns = ("Same-genus hit species", "Other-genus hit species") if parameters["close_rank"] == "genus" else (
        "Close-group hit species", "Outside-group hit species")
    hit_position = 3 + len(mobile_fields)
    fields[hit_position:hit_position] = ("close_hit_species", "distal_hit_species")
    headings[hit_position + 1:hit_position + 1] = hit_columns
    grades = {}
    for r in scores:
        call = r.get("inheritance_call") or inheritance_call(r, threshold, min_close)
        grades[r["orf_id"]] = call if call in INHERITANCE_LABELS else "unresolved"
    neighbours = hgt_neighbours(scores, grades)
    context = {r["orf_id"]: {key: context_number(r.get(key)) for key, _, _ in CONTEXT_COLUMNS}
               for r in scores}
    for orf, count in neighbours.items():
        context[orf]["hgt_neighbours"] = count
    shown_context = [(key, heading, style) for key, heading, style in CONTEXT_COLUMNS
                     if key == "hgt_neighbours" or any(values[key] is not None for values in context.values())]
    fields[hit_position:hit_position] = [key for key, _, _ in shown_context]
    headings[hit_position + 1:hit_position + 1] = [heading for _, heading, _ in shown_context]
    context_styles = {key: style for key, _, style in shown_context}
    eggnog = {}
    if functional:
        eggnog = {orf: annotation_columns(functional["annotations"], orf) for orf in grades}
        eggnog_position = hit_position + len(shown_context)
        fields[eggnog_position:eggnog_position] = ["eggnog_cog", "eggnog_name", "eggnog_kegg_ko"]
        headings[eggnog_position + 1:eggnog_position + 1] = ["COG category", "eggNOG name", "KEGG KO"]
    predictions = {}
    limited_count = 0
    for r in scores:
        values = []
        orf = r["orf_id"]
        for f in fields:
            if f == "normalized_bitscores":
                bits = (r.get("close_normalized_bitscore"), r.get("donor_normalized_bitscore"))
                values.append(" / ".join("NA" if value is None else f"{float(value):.3f}" for value in bits))
                continue
            if f in context_styles:
                values.append(format_context(context[orf][f], context_styles[f]))
                continue
            if f.startswith("eggnog_"):
                values.append(eggnog[orf][f] or "-")
                continue
            v = r.get(f)
            if f in mobile_fields:
                v = v or "-"
            if f == "flags":
                v = ((v or "").replace("rbh_50pct_fallback", "50% RBH fallback")
                     .replace("orthology_low_coverage", "Orthology supported by partial alignments")
                     .replace("orthology_narrow_margin", f"Top close RBH leads by at most {ORTHOLOGOUS_MARGIN:g} after normalization"))
                v = "; ".join(HGT_RBH_NOTES.get(flag, flag) for flag in v.split(";"))
                if r.get("orthologous_support") == "single_close_hit":
                    v = "; ".join(filter(None, (v, "Orthology supported by one close hit")))
                if r.get("orthologous_support") == "best_close_hit":
                    v = "; ".join(filter(None, (v, "Orthology supported by top close hit")))
                if r.get("hgt_support") == "limited" and r.get("top_hit_normalized_bitscore") is not None:
                    best = float(r["top_hit_normalized_bitscore"])
                    v = "; ".join(filter(None, (v, f"Best outside RBH / query self {best:.3f}")))
            display = "NA" if v is None else f"{v:.3f}" if isinstance(v, float) else str(v)
            if f in scored_species_fields:
                valid = r.get(scored_species_fields[f])
                if valid is not None:
                    display = str(valid) if v is None else f"{display} / {valid}"
            values.append(display)
        links = []
        encoded_orf = quote(orf, safe="")
        if orf in distributed_orfs:
            links.append(["Hit distribution", distributions["index"] + "?orf=" + encoded_orf])
        if orf in plotted_orfs:
            page = distances.get("orf_pages", {}).get(orf)
            href = ((Path(distances["index"]).parent / page).as_posix() if page else distances["index"])
            if orf in blastp_only:
                links.append(["BLASTP p-distance", href + "?orf=" + encoded_orf + "&metric=blastp"])
            else:
                links.append(["Branch lengths", href + "?orf=" + encoded_orf])
        grade = grades[orf]
        predictions[orf] = prediction_label(grade, r.get("hgt_support"), r.get("flags"))
        limited_count += grade == "hgt_candidate" and r.get("hgt_support") == "limited"
        if orf in tree_pages and orf in plotted_orfs:
            links.append(["Gene tree", href + "?orf=" + encoded_orf + "#inline-tree"])
        sort_values = {i + 1: r[f] for i, f in enumerate(fields)
                       if isinstance(r.get(f), (int, float)) and f not in scored_species_fields}
        sort_values.update({i + 1: context[orf][f] for i, f in enumerate(fields)
                            if f in context_styles and context[orf][f] is not None})
        if normalized:
            for key in ("close_normalized_bitscore", "donor_normalized_bitscore"):
                if r.get(key) is not None:
                    sort_values[key] = float(r[key])
        zoom_columns = [1, 2] if r.get("gene") else [1]
        rows.append(dict(id=orf, cells=[predictions[orf], *values], classification=grade,
                         links={1: links} if links else {}, zoom_columns=zoom_columns, sort_values=sort_values))
    extra_sorts = ((("Normalized bit score, close", "close_normalized_bitscore"),
                    ("Normalized bit score, distal", "donor_normalized_bitscore")) if normalized else ())
    gene_table = paginated_table("genes", headings, rows, classifications=INHERITANCE_LABELS,
                                 multi_value={len(headings) - 1: "; "}, extra_sorts=extra_sorts)
    hit_criteria = ""
    if parameters.get("hit_mode") == "rbh":
        query_cover = parameters["min_query_cover"]
        subject_cover = parameters["min_subject_cover"]
        hit_criteria = (
            f"<p>Scoring uses one best hit per species after applying at least {query_cover:.0%} query and "
            f"{subject_cover:.0%} subject coverage. Each hit must return the original ORF as its unique best hit "
            "with at least 80% coverage of both proteins. All qualifying hits are available to scoring.</p>"
        )
        if parameters.get("rbh_coverage_fallback"):
            hit_criteria += (
                "<p>ORFs with zero primary reciprocal best hits are checked again with at least 50% coverage of both "
                "proteins in both directions. The Flags column marks these results as 50% RBH fallback.</p>"
            )
            identity_floor = parameters.get("orthologous_fallback_min_identity")
            if identity_floor is not None:
                gap_requirement = "after normalization" if narrow_margin else f"by more than {ORTHOLOGOUS_MARGIN:g} after normalization"
                hit_criteria += (
                    "<p><strong>Orthologous (low coverage)</strong> marks vertical-compatible evidence from partial "
                    "alignments. The strongest hit overall must be close, "
                    f"have at least {identity_floor:g}% amino acid identity, and beat the best outside hit "
                    f"{gap_requirement} when an outside hit exists. "
                    "This label describes the aligned region. ORF and region scores use the standard quality rule.</p>"
                )
    median_criteria = ""
    if adaptive:
        query_cover = parameters["min_query_cover"]
        subject_cover = parameters["min_subject_cover"]
        if not hit_criteria:
            hit_criteria = (f"<p>Scoring uses one best hit per species after applying at least {query_cover:.0%} "
                            f"query and {subject_cover:.0%} subject coverage.</p>")
        median_criteria = (
            "<p>The close group is scored by the median of its top k "
            "self-normalized bit scores, with k = max(2, min(⌈N / 2⌉, max(5, ⌈√N⌉))) for N ≥ 2 valid species hits.</p>"
            "<p>Close used / valid gives k / N for the close group.</p>"
        )
        if not distal_top_hit:
            median_criteria += "<p>The same median rule is applied to each supported distal taxon.</p>"
    if distal_top_hit:
        min_donor = max(2 if adaptive else 1, parameters.get("min_donor_species", 2))
        median_criteria += (
            f"<p>Each distal taxon with at least {min_donor} valid reference species is scored by its highest self-normalized bit score. "
            "Distal used / valid shows the one scored hit and the number of valid species in the selected taxon.</p>"
        )
    elif adaptive:
        median_criteria += "<p>Distal used / valid gives k / N for the selected candidate taxon.</p>"
    limited_criteria = ""
    minimum_normalized = parameters.get("limited_hgt_min_normalized")
    if parameters.get("hgt_top_rbh"):
        limited_criteria = (
            "<p><strong>HGT (limited support)</strong> marks an otherwise unresolved ORF when an outside hit "
            "has the highest bit score among retained reciprocal best hits, including a tie with a close hit. "
            "A single outside species can qualify. The rule also applies to hits retained by the 50% coverage fallback. "
            "The Flags column identifies cross-group ties, single-species support in the top outside taxon, "
            "and low-coverage searches. This label appears under the HGT filter and is a candidate for review.</p>"
        )
        short_rbh = parameters.get("short_rbh_conservation")
        if short_rbh:
            limited_criteria += (
                f'<p>Proteins of {short_rbh["max_length_aa"]} amino acids or fewer stay <strong>Unknown</strong> '
                f'if near-identical best hits represent at least {short_rbh["min_conserved_genera"]} genera '
                f'and {short_rbh["min_conserved_fraction"]:.0%} of the top {short_rbh["top_genera"]} genera. '
                'The comparison includes bit-score ties at the cutoff and uses one best hit per genus. '
                f'Near-identical hits have at least {short_rbh["min_identity"]:g}% amino-acid identity '
                f'and cover at least {short_rbh["min_coverage"]:.0%} of both proteins.</p>'
            )
    elif minimum_normalized is not None:
        limited_criteria = (
            "<p><strong>HGT (limited support)</strong> marks lower-confidence candidates when close or distal "
            "taxon support is sparse. At least two outside species must have reciprocal best hits with at least "
            "80% coverage of both proteins in both directions. These species may belong to different taxa. "
            f"The strongest overall hit must be outside, pass the hit quality filter and score at least {minimum_normalized:.2f} "
            f"after normalization. If close hits are available, it must exceed their highest normalized score by at least {threshold:g}. "
            "These calls appear under the HGT filter. ORF and region scores follow the standard criteria.</p>"
        )
    comparison_requirement = f"by more than {ORTHOLOGOUS_MARGIN:g}"
    narrow_criteria = ""
    if narrow_margin:
        comparison_requirement = "in the retained reciprocal best hits"
        narrow_criteria = (
            f"<p><strong>Orthologous (narrow margin)</strong> marks a close-group lead of at most {ORTHOLOGOUS_MARGIN:g} "
            "in normalized bit score when the standard call was inconclusive. Both notes appear when this conclusion "
            "also relies on a partial alignment.</p>"
        )
    criteria = f'''<details class="inheritance-criteria"><summary>Prediction criteria</summary><ul>
<li><strong>Orthologous</strong> marks a hit pattern consistent with vertical inheritance. An ORF can qualify through
its score or through support from the strongest close hit.</li>
<li><strong>HGT</strong> marks a candidate for phylogenetic review. The standard call uses a positive ORF score of at least {threshold:g}.</li>
<li><strong>Unknown</strong> covers insufficient or inconclusive evidence.</li></ul>
<p>The standard HGT call requires quality checks and hits in at least {min_close} close reference species. For additional Orthologous
calls, the strongest hit overall must be close and pass the quality filter. When an outside hit is present, the normalized
score of the best close hit must exceed the strongest outside hit {comparison_requirement}.
The Flags column notes support from the best close hit.</p>{narrow_criteria}
<p>{hit_columns[0]} and {hit_columns[1]} count distinct species across all retained hits.</p>
<p>The distal taxon support threshold applies to the standard HGT call. If no distal taxon reaches that threshold, the strongest
distal hit can still be used for an Orthologous call when it scores at or below the close median and the best
overall hit is close. These sparse-distal comparisons are excluded from HGT region scoring.</p>
<p>Each bit score is divided by the bit score of the query protein aligned to itself. The ORF score subtracts the close value from the distal value.</p>{hit_criteria}{median_criteria}{limited_criteria}</details>''' + context_notes(manifest.get("gene_context"), context_styles)
    chart_exclusions = set(manifest.get("linear_window_origin_crossing_orfs", []))
    compact = [{k: r.get(k) for k in ("orf_id", "contig", "start", "end", "gene", "product", "orf_score", "window_score", "flags", "donor_label")}
               for r in scores]
    origin_spanning = (composition or {}).get("origin_spanning", {})
    for row in compact:
        row["prediction"] = predictions[row["orf_id"]]
        row["tree_status"] = tree_status.get(row["orf_id"], "")
        for key in ("gene_gc", "gc_delta", "gc3_delta", "cai"):
            if context[row["orf_id"]].get(key) is not None:
                row[key] = round(context[row["orf_id"]][key], 3)
        if row["orf_id"] in chart_exclusions:
            row["chart_excluded"] = True
        if row["orf_id"] in origin_spanning:
            row["origin_parts"] = origin_spanning[row["orf_id"]]
    region_rows = ''.join('<tr>' + ''.join('<td>' + html.escape(str(r.get(k, ""))) + '</td>' for k in
                          ("region_id", "contig", "start", "end", "n_orfs", "mean_window_score", "donor_taxon")) + '</tr>' for r in regions)
    options = ''.join('<option>' + html.escape(c) + '</option>' for c in sorted({r["contig"] for r in scores}))
    counts = manifest["counts"]
    label = html.escape(manifest.get("database_label", "Unspecified reference database"))
    version = html.escape(str(manifest.get("version", __version__)))
    resource_links = []
    if manifest.get("sankey"):
        resource_links.append(("sankey.html", "Contig-to-taxon Sankey"))
    if distributions:
        resource_links.append((distributions["index"], "Hit distributions by ORF"))
    if "index" in distances:
        resource_links.append((distances["index"], "Distance plots by gene"))
    if "status_tsv" in distances:
        resource_links.append((distances["status_tsv"], "Plot status for all ORFs (TSV)"))
    if mobile:
        resource_links.append((mobile["regions_tsv"], "Mobile-element regions (TSV)"))
        resource_links.append((mobile["overlaps_tsv"], "Mobile-element evidence by gene (TSV)"))
        resource_links.append((mobile["orfs_tsv"], "All mobile-element gene labels (TSV)"))
    resources = ""
    if resource_links:
        resources = '<p>' + ' · '.join(f'<a href="{html.escape(href, quote=True)}">{text}</a>'
                                      for href, text in resource_links) + '</p>'
    plot_count = f'<div><b>{len(plotted_orfs):,}</b>ORFs with distance plots</div>' if distances else ''
    summary = ""
    comparison = manifest.get("score_comparison")
    if comparison:
        summary = (f'<p><strong>HGT candidates</strong> · {comparison["previous_hgt"]:,} → {comparison["updated_hgt"]:,}'
                   f' · {comparison["retained_hgt"]:,} retained · {comparison["removed_hgt"]:,} dropped'
                   f' · {comparison["new_hgt"]:,} newly selected</p>')
    if limited_count:
        summary += f'<p><strong>HGT (limited support)</strong> · {limited_count:,} included in HGT</p>'
    mobile_note = ""
    if mobile:
        minimum = mobile["minimum_cds_overlap"]
        mobile_note = (
            f'<details class="inheritance-criteria"><summary>Mobile-element annotation</summary>'
            f'<p>ISEScan and MobileElementFinder annotate IS and transposons. geNomad identifies prophage regions, '
            f'viral contigs and individual viral hallmark genes. A region or marker must overlap at least {minimum:.0%} '
            f'of the CDS to appear in the table. “Transposase (input annotation)” comes from the supplied gene product.</p>'
            f'<p>{mobile["genes_with_is_transposon"]:,} genes carry an IS or transposon label. '
            f'{mobile["genes_with_phage_evidence"]:,} genes have phage evidence. Region membership indicates genomic '
            f'context. The HGT score uses similarity evidence independently of these annotations.</p></details>'
        )
    evalue_cutoff = f' | Search E-value cutoff · {parameters["evalue"]:g}' if "evalue" in parameters else ""
    genome_view = genome_tracks_html(options, compact, regions, manifest["parameters"], composition, bool(chart_exclusions))
    enrichment = enrichment_panel(functional, scores, grades, predictions, threshold) if functional else ""
    page = '''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HGT_Finder local report</title>
<style>body{font:14px/1.6 system-ui;margin:0;color:#173140;background:#f7fafc}main{max-width:1450px;margin:auto;padding:24px}h1{margin-bottom:4px}header p{margin-top:0;color:#496573}.notice{padding:14px;background:#fff4db;border-left:4px solid #d39c23;margin:16px 0}.cards{display:flex;gap:18px;flex-wrap:wrap}.cards div{background:white;border:1px solid #d5e1e8;padding:12px 18px;border-radius:8px}.cards b{display:block;font-size:24px}.controls{display:flex;gap:12px;flex-wrap:wrap;margin:16px 0}input,select,button{padding:6px;font:inherit}canvas{display:block;width:100%;height:280px;background:white;border:1px solid #ccd9e1}table{border-collapse:collapse;width:100%;font-size:12px;background:white;color:black}td,th{border:1px solid black;padding:6px;text-align:left}th{position:sticky;top:0;background:white}.scroll{max-height:530px;overflow:auto}a{color:#14628f}.legend{color:#4b6271}#hover{min-height:50px;padding:8px;background:#eef4f7;white-space:pre-wrap}</style>
<style>''' + TABLE_STYLE + '''.report-table td,.report-table th{border:0;border-bottom:1px solid #d5e1e8}.report-table td:nth-child(4){min-width:14em}
.report-table td:nth-child(3){white-space:nowrap}
#genes thead tr:first-child th{white-space:normal}
#genes :is(th,td):last-child{width:62em;min-width:62em;overflow-wrap:anywhere}
#genes .column-filters th:last-child select{max-width:100%}
@media (min-width:1500px){
  main > .report-table{--wide-table-width:min(2900px,calc(100vw - 48px));width:var(--wide-table-width);margin-inline:calc((100% - var(--wide-table-width)) / 2)}
}
.inheritance-criteria{color:#47616d}.inheritance-criteria summary{cursor:pointer;width:max-content}
.genome-track{position:relative}.genome-track canvas{height:154px;box-sizing:border-box}.genome-track[data-genome-track=score] canvas{height:210px}
.track-cursor{position:absolute;top:1px;bottom:28px;width:1px;background:#8298a8;pointer-events:none}.track-legend{margin:.3rem 0 1.1rem;color:#496573}
.genome-view h3{margin:1.1rem 0 .3rem}.genome-view #view-location{margin:.25rem 0;color:#325571}.genome-view #window-summary{color:#496573}
.report-table .gene-zoom{padding:0;border:0;background:transparent;color:#14628f;font:inherit;text-decoration:underline;cursor:pointer}
''' + ENRICHMENT_STYLE + '''
</style>
<main><header><h1>HGT_Finder · ''' + version + '''</h1><p>ORF similarity screening and candidate regions</p></header>
<div class="notice">Scores and predictions summarize similarity evidence. Candidate taxa identify reference matches. Evaluating transfer, donor identity, or gene absence requires additional evidence.</div>
<p><strong>Reference database</strong> · ''' + label + '''</p>
<div class="cards"><div><b>''' + f'{counts["orfs"]:,}' + '''</b>ORFs screened</div><div><b>''' + f'{counts["window_eligible_orfs"]:,}' + '''</b>ORFs eligible for window scoring</div><div><b>''' + f'{len(regions):,}' + '''</b>Candidate regions</div>''' + plot_count + '''</div>
<p>Close rank · ''' + html.escape(parameters["close_rank"]) + ''' | Candidate taxon rank · ''' + html.escape(parameters["donor_rank"]) + ''' | Window · ''' + str(parameters["window"]) + ''' ORFs | Score threshold · ''' + str(threshold) + evalue_cutoff + '''</p>
''' + summary + resources + '''
<h2 id="gene-list">Genes</h2><p>Select an ORF ID or gene name to zoom the genome view below to the gene and 1 kb on either side; the page stays on the table. Use Sort by or a column heading to sort.</p>''' + criteria + mobile_note + gene_table + enrichment + genome_view + '''
<h2>Candidate regions</h2><p>Region boundaries span ORFs selected by the moving-average threshold.</p><div class="scroll"><table><tr><th>Region</th><th>Contig</th><th>Start</th><th>End</th><th>ORFs</th><th>Mean window score</th><th>Candidate taxon</th></tr>''' + region_rows + '''</table></div>
<p><a href="orf_scores.tsv">ORF scores (TSV)</a> · <a href="regions.tsv">Candidate regions (TSV)</a> · <a href="taxon_summaries.tsv">Hit summaries by taxon (TSV)</a> · <a href="run.json">Run parameters and inputs</a></p></main>
</html>'''
    path.write_text(page, encoding="utf-8")


def context_notes(summary, shown):
    """Explain the per-gene context columns; the genome view below keeps the sliding-window tracks."""
    summary = summary or {}
    items = []
    if "mobile_distance_bp" in shown:
        items.append("<li><strong>Nearest IS / phage</strong> gives the gap in bp to the closest gene with an IS, "
                     "transposon or phage label on the same contig; 0 marks a labelled or overlapping gene.</li>")
    if "trna_distance_bp" in shown:
        count = summary.get("trna_genes")
        items.append("<li><strong>Nearest tRNA</strong> gives the gap in bp to the closest tRNA or tmRNA gene"
                     + (f" ({count:,} in the query annotation)" if count is not None else "")
                     + ". Genomic islands often integrate next to tRNA genes. NA means the contig has none.</li>")
    items.append("<li><strong>HGT calls within ±5 genes</strong> counts other HGT calls, including limited support, "
                 "among the five neighbouring genes on each side. Clusters can indicate a block acquired together.</li>")
    if "gene_gc" in shown:
        gc, gc3 = summary.get("genome_cds_gc"), summary.get("genome_cds_gc3")
        mean = f" ({gc:.1f}% GC and {gc3:.1f}% GC3 across all CDS)" if gc is not None and gc3 is not None else ""
        items.append("<li><strong>Gene GC</strong> is the GC content of the CDS. <strong>ΔGC</strong> and "
                     f"<strong>ΔGC3</strong> subtract the pooled CDS mean{mean} in percentage points; GC3 uses "
                     "third codon positions. The genome view below plots GC and dinucleotide deviation in sliding "
                     "windows around each gene.</li>")
    if "cai" in shown:
        reference = summary.get("cai_reference_genes")
        items.append("<li><strong>CAI</strong> is the codon adaptation index relative to ribosomal protein genes"
                     + (f" ({reference:,} genes)" if reference else "")
                     + ". Recently acquired genes often have lower values than highly expressed native genes.</li>")
    return ('<details class="inheritance-criteria"><summary>Gene context columns</summary><ul>' + "".join(items)
            + "</ul><p>These columns support review and do not change the prediction.</p></details>")


def genome_tracks_html(options, orfs, regions, parameters, composition, chart_exclusions):
    data = dict(orfs=orfs, regions=[[r["contig"], int(r["start"]), int(r["end"])] for r in regions],
                threshold=parameters["threshold"], max_gap=parameters["max_gap_bp"], composition=composition)
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    payload = payload.replace("<", "\\u003c").replace("&", "\\u0026")
    script = Path(__file__).with_name("report_genome.js").read_text(encoding="utf-8")
    notes = ''
    if composition and composition.get("origin_spanning"):
        notes = ('<p>Origin-spanning genes open across the circular contig boundary. '
                 'They receive an ORF prediction and are excluded from linear moving averages.</p>')
    elif chart_exclusions:
        notes = '<p>Origin-spanning genes receive an ORF prediction and are excluded from linear moving averages.</p>'
    window = ''
    extra_tracks = ''
    if composition:
        windows = ''.join(f'<option value="{size}"{" selected" if size == 1000 else ""}>{size:,} bp</option>'
                          for size in composition["sizes"])
        window = f'<label>Composition window <select id="track-window">{windows}</select></label>'
        extra_tracks = '''<h3>GC content (%)</h3>
<div class="genome-track" data-genome-track="gc"><canvas aria-label="GC content by window"></canvas><span class="track-cursor" hidden></span></div>
<p class="track-legend">The dashed line shows contig-wide GC content. The gray band shows the central 95% across windows of this size.</p>
<h3>Dinucleotide composition deviation (δ)</h3>
<div class="genome-track" data-genome-track="delta"><canvas aria-label="Dinucleotide composition deviation by window"></canvas><span class="track-cursor" hidden></span></div>
<p class="track-legend">Larger values indicate a greater difference in dinucleotide composition after accounting for base frequencies. The dashed line marks the 95th percentile across windows of this size.</p>'''
    else:
        extra_tracks = '<p>Provide the query DNA sequence to show the GC and dinucleotide composition tracks.</p>'
    return f'''<section class="genome-view" aria-labelledby="genome-view">
<h2 id="genome-view" tabindex="-1">HGT candidates along the genome</h2>
{notes}
<div class="controls"><label>Contig <select id="contig">{options}</select></label>
<label>Start (bp) <input id="from" type="number" min="1"></label><label>End (bp) <input id="to" type="number" min="1"></label>
<button id="draw" type="button">Show range</button><button id="reset" type="button">Full contig</button>{window}</div>
<p id="view-location" aria-live="polite"></p><p id="window-summary"></p>
<p id="selected-gene-status" aria-live="polite" hidden></p>
<h3>Similarity screening score</h3>
<div class="genome-track" data-genome-track="score"><canvas id="plot" aria-label="ORF scores by genome position"></canvas><span class="track-cursor" hidden></span></div>
<p class="track-legend">Gray dots show ORF scores, the blue line shows the moving average, and the dashed orange line marks the region threshold. Shading marks candidate regions in orange and the selected gene in blue.</p>
{extra_tracks}
<div id="hover"></div><p><a href="#gene-list">Back to the gene table</a></p>
</section><script type="application/json" id="genome-track-data">{payload}</script><script>{script}</script>'''
