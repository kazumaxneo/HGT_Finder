"""Standalone local HTML: no CDN, remote assets, telemetry or uploads."""
import html
import json
from pathlib import Path
from urllib.parse import quote

from . import __version__
from .core import inheritance_call
from .report_table import TABLE_STYLE, paginated_table


INHERITANCE_LABELS = {
    "hgt_candidate": "水平伝播候補",
    "vertical_compatible": "垂直遺伝と整合",
    "unresolved": "保留",
}


def write_report(path: Path, scores, regions, manifest, *, composition=None):
    fields = ["orf_id", "gene", "product", "contig", "start", "end", "orf_score", "window_score",
              "window_valid_orfs", "close_hit_species", "donor_species", "donor_label",
              "window_donor_agreement", "top_hit_pident", "top_hit_qcov", "top_hit_scov", "top_hit_quality", "quality_status", "flags"]
    headings = ["判定（一次選別）", "ORF", "遺伝子", "注釈", "contig", "開始", "終了", "ORFスコア", "移動平均",
                "有効ORF数", "近縁ヒット種数", "候補系統の種数", "類似先の候補系統",
                "window系統一致率", "最高ヒットの一致率 (%)", "query coverage", "subject coverage", "ヒット品質", "品質評価", "注意点"]
    rows = []
    distances = manifest.get("branch_distances", {})
    plotted_orfs = set(distances.get("orf_ids", []))
    distributions = manifest.get("hit_distributions", {})
    distributed_orfs = set(distributions.get("orf_ids", []))
    parameters = manifest["parameters"]
    threshold = parameters["threshold"]
    min_close = parameters.get("min_close_species", 3)
    for r in scores:
        values = []
        for f in fields:
            v = r.get(f)
            values.append("NA" if v is None else f"{v:.3f}" if isinstance(v, float) else str(v))
        orf = r["orf_id"]
        links = []
        encoded_orf = quote(orf, safe="")
        if orf in distributed_orfs:
            links.append([values[0], distributions["index"] + "?orf=" + encoded_orf])
            values[0] = ""
        if orf in plotted_orfs:
            page = distances.get("orf_pages", {}).get(orf)
            href = ((Path(distances["index"]).parent / page).as_posix() if page else distances["index"])
            links.append(["枝長比較", href + "?orf=" + encoded_orf])
        call = r.get("inheritance_call") or inheritance_call(r, threshold, min_close)
        grade = call if call in INHERITANCE_LABELS else "unresolved"
        zoom = 2 if r.get("gene") else 1
        rows.append(dict(id=orf, cells=[INHERITANCE_LABELS[grade], *values], classification=grade,
                         links={1: links} if links else {}, zoom=zoom))
    gene_table = paginated_table("genes", headings, rows, classifications=INHERITANCE_LABELS)
    criteria = f'''<details class="inheritance-criteria"><summary>判定基準</summary><ul>
<li>水平伝播候補は、品質と支持の条件を満たし、近縁ヒットが{min_close}種以上、ORFスコアが正で{threshold:g}以上の遺伝子です。</li>
<li>垂直遺伝と整合するのは、品質と支持の条件を満たし、近縁ヒットが{min_close}種以上、ORFスコアが0以下で、最良ビットスコアが近縁側で高い遺伝子です。</li>
<li>保留には、比較データが不足している遺伝子や、両基準のどちらにも該当しない遺伝子が入ります。</li></ul></details>'''
    chart_exclusions = set(manifest.get("linear_window_origin_crossing_orfs", []))
    compact = [{k: r.get(k) for k in ("orf_id", "contig", "start", "end", "gene", "product", "orf_score", "window_score", "flags", "donor_label")}
               for r in scores]
    for row in compact:
        if row["orf_id"] in chart_exclusions:
            row["chart_excluded"] = True
    region_rows = ''.join('<tr>' + ''.join('<td>' + html.escape(str(r.get(k, ""))) + '</td>' for k in
                          ("region_id", "contig", "start", "end", "n_orfs", "mean_window_score", "donor_taxon")) + '</tr>' for r in regions)
    options = ''.join('<option>' + html.escape(c) + '</option>' for c in sorted({r["contig"] for r in scores}))
    counts = manifest["counts"]
    label = html.escape(manifest.get("database_label", "Unspecified reference database"))
    version = html.escape(str(manifest.get("version", __version__)))
    resource_links = []
    if manifest.get("sankey"):
        resource_links.append(("sankey.html", "Contig → 分類群のサンキープロット"))
    if distributions:
        resource_links.append((distributions["index"], "ORFごとの分類群別ヒット分布"))
    if "index" in distances:
        link_label = "枝長比較の遺伝子一覧" if distances.get("orf_pages") else "枝長比較を開く"
        resource_links.append((distances["index"], link_label))
    if "status_tsv" in distances:
        resource_links.append((distances["status_tsv"], "全ORFの作図状況（TSV）"))
    resources = ""
    if resource_links:
        resources = '<p>' + ' · '.join(f'<a href="{html.escape(href, quote=True)}">{text}</a>'
                                      for href, text in resource_links) + '</p>'
    plot_count = f'<div><b>{len(plotted_orfs):,}</b>枝長比較図を作成したORF</div>' if distances else ''
    genome_view = genome_tracks_html(options, compact, regions, manifest["parameters"], composition, bool(chart_exclusions))
    page = '''<!doctype html><html lang="ja"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>HGT_Finder local report</title>
<style>body{font:14px/1.6 system-ui;margin:0;color:#173140;background:#f7fafc}main{max-width:1450px;margin:auto;padding:24px}h1{margin-bottom:4px}header p{margin-top:0;color:#496573}.notice{padding:14px;background:#fff4db;border-left:4px solid #d39c23;margin:16px 0}.cards{display:flex;gap:18px;flex-wrap:wrap}.cards div{background:white;border:1px solid #d5e1e8;padding:12px 18px;border-radius:8px}.cards b{display:block;font-size:24px}.controls{display:flex;gap:12px;flex-wrap:wrap;margin:16px 0}input,select,button{padding:6px;font:inherit}canvas{display:block;width:100%;height:280px;background:white;border:1px solid #ccd9e1}table{border-collapse:collapse;width:100%;font-size:12px;background:white;color:black}td,th{border:1px solid black;padding:6px;text-align:left}th{position:sticky;top:0;background:white}.scroll{max-height:530px;overflow:auto}a{color:#14628f}.legend{color:#4b6271}#hover{min-height:50px;padding:8px;background:#eef4f7;white-space:pre-wrap}</style>
<style>''' + TABLE_STYLE + '''.report-table td,.report-table th{border:0;border-bottom:1px solid #d5e1e8}.report-table td:nth-child(4){min-width:14em}
.report-table td:nth-child(3){white-space:nowrap}.report-table [data-classification] td:first-child{font-weight:650;color:#52636e}
.report-table [data-classification=hgt_candidate] td:first-child{color:#974124}
.report-table [data-classification=vertical_compatible] td:first-child{color:#18634f}
.inheritance-criteria{color:#47616d}.inheritance-criteria summary{cursor:pointer;width:max-content}
.genome-track{position:relative}.genome-track canvas{height:154px;box-sizing:border-box}.genome-track[data-genome-track=score] canvas{height:210px}
.track-cursor{position:absolute;top:1px;bottom:28px;width:1px;background:#8298a8;pointer-events:none}.track-legend{margin:.3rem 0 1.1rem;color:#496573}
.genome-view h3{margin:1.1rem 0 .3rem}.genome-view #view-location{margin:.25rem 0;color:#325571}.genome-view #window-summary{color:#496573}
.report-table .gene-zoom{padding:0;border:0;background:transparent;color:#14628f;font:inherit;text-decoration:underline;cursor:pointer}
</style>
<main><header><h1>HGT_Finder · ''' + version + '''</h1><p>ORFの類似性分布と連続領域の探索</p></header>
<div class="notice">スコアはHGT確率ではありません。候補系統は類似配列を持つ参照系統で、歴史的ドナーを確定するものではありません。近縁ヒット未検出は、生物学的な遺伝子の不在を証明しません。</div>
<p><strong>参照DB：</strong>''' + label + '''</p>
<div class="cards"><div><b>''' + f'{counts["orfs"]:,}' + '''</b>ORF</div><div><b>''' + f'{counts["window_eligible_orfs"]:,}' + '''</b>windowに使用できるORF</div><div><b>''' + f'{len(regions):,}' + '''</b>仮の閾値で選んだ候補領域</div>''' + plot_count + '''</div>
<p>近縁の境界：''' + html.escape(manifest["parameters"]["close_rank"]) + ''' ／ 候補系統の集計単位：''' + html.escape(manifest["parameters"]["donor_rank"]) + ''' ／ window：''' + str(manifest["parameters"]["window"]) + ''' ORF ／ 仮の領域閾値：''' + str(manifest["parameters"]["threshold"]) + '''</p>
''' + resources + '''
<h2 id="gene-list">遺伝子一覧</h2><p>ヒット情報に基づく一次判定で絞り込めます。遺伝子名を選ぶと、前後1 kbを含む範囲をグラフで表示します。</p>''' + criteria + gene_table + genome_view + '''
<h2>候補領域</h2><p>境界は移動平均で選ばれたORFの範囲です。転移の切断点を推定したものではありません。</p><div class="scroll"><table><tr><th>領域</th><th>contig</th><th>開始</th><th>終了</th><th>ORF数</th><th>平均windowスコア</th><th>候補系統</th></tr>''' + region_rows + '''</table></div>
<p><a href="orf_scores.tsv">ORFスコアTSV</a> · <a href="regions.tsv">候補領域TSV</a> · <a href="taxon_summaries.tsv">分類群別ヒット分布TSV</a> · <a href="run.json">パラメーター・入力・実行記録</a></p></main>
</html>'''
    path.write_text(page, encoding="utf-8")


def genome_tracks_html(options, orfs, regions, parameters, composition, chart_exclusions):
    data = dict(orfs=orfs, regions=[[r["contig"], int(r["start"]), int(r["end"])] for r in regions],
                threshold=parameters["threshold"], max_gap=parameters["max_gap_bp"], composition=composition)
    payload = json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
    payload = payload.replace("<", "\\u003c").replace("&", "\\u0026")
    script = Path(__file__).with_name("report_genome.js").read_text(encoding="utf-8")
    notes = '<p>環状配列の起点をまたぐCDSは遺伝子一覧で確認できます。</p>' if chart_exclusions else ''
    window = ''
    extra_tracks = ''
    if composition:
        windows = ''.join(f'<option value="{size}"{" selected" if size == 1000 else ""}>{size:,} bp</option>'
                          for size in composition["sizes"])
        window = f'<label>塩基組成の窓幅 <select id="track-window">{windows}</select></label>'
        extra_tracks = '''<h3>GC含量 (%)</h3>
<div class="genome-track" data-genome-track="gc"><canvas aria-label="窓ごとのGC含量"></canvas><span class="track-cursor" hidden></span></div>
<p class="track-legend">破線はコンティグ全体のGC含量、灰色帯は同じ窓幅でのGC含量の中央95%です。</p>
<h3>隣り合う2塩基の組成のずれ（δ）</h3>
<div class="genome-track" data-genome-track="delta"><canvas aria-label="窓ごとのジヌクレオチド組成のずれ"></canvas><span class="track-cursor" hidden></span></div>
<p class="track-legend">塩基の比率を考慮しても、2塩基の並び方がコンティグ全体と異なるほど値が高くなります。破線は全窓の95パーセンタイルです。</p>
<p class="track-legend">帯と破線はコンティグ内の分布の目安です。高いORFスコアと塩基組成の偏りが重なる領域を確認できます。</p>'''
    else:
        extra_tracks = '<p>クエリの塩基配列がある実行では、GC含量と2塩基組成も表示できます。</p>'
    return f'''<section class="genome-view" aria-labelledby="genome-view">
<h2 id="genome-view" tabindex="-1">ゲノム座標で見るHGT候補</h2>
{notes}
<div class="controls"><label>コンティグ <select id="contig">{options}</select></label>
<label>開始bp <input id="from" type="number" min="1"></label><label>終了bp <input id="to" type="number" min="1"></label>
<button id="draw" type="button">範囲を表示</button><button id="reset" type="button">コンティグ全体</button>{window}</div>
<p id="view-location" aria-live="polite"></p><p id="window-summary"></p>
<h3>類似性に基づく一次選別スコア</h3>
<div class="genome-track" data-genome-track="score"><canvas id="plot" aria-label="ゲノム座標ごとのORFスコア"></canvas><span class="track-cursor" hidden></span></div>
<p class="track-legend">灰色の点はORFスコア、青線は移動平均、橙の破線は一次選別の領域閾値です。淡い橙は候補領域、青い帯は選んだ遺伝子です。</p>
{extra_tracks}
<div id="hover"></div><p><a href="#gene-list">遺伝子一覧に戻る</a></p>
</section><script type="application/json" id="genome-track-data">{payload}</script><script>{script}</script>'''
