(function () {
  'use strict';
  const {rankNames, escape, speciesName, taxonKey, color, treeNote, treeSvg} =
    typeof module !== 'undefined' ? require('./phylogeny_view.js') : phylogenyView;
  const yLabels = {
    gene: 'Gene-tree patristic distance', blastp: 'BLASTP p-distance (1 − identity)',
    residual: 'Observed − fitted distance', ratio: 'Observed / fitted distance',
  };
  const fmt = n => Number(n.toPrecision(4)).toString();
  const autoFocusLabels = {nearest_gene_distance: 'Closest in gene tree', nearest_blastp_distance: 'Closest by BLASTP p-distance'};
  const isAutoFocus = (entry, tip) => entry.focus === tip && Object.hasOwn(autoFocusLabels, entry.focus_source);
  const focusLabel = (entry, tip) => isAutoFocus(entry, tip) ? autoFocusLabels[entry.focus_source] : 'Selected reference';
  const percentOfFit = point => Number.isFinite(point.ratio) ? `${fmt(100 * point.ratio)}%` : '';
  const blastpDistance = (point, query) => {
    if (point.tip === query) return 0;
    return Number.isFinite(point.pident) && point.pident >= 0 && point.pident <= 100
      ? (100 - point.pident) / 100 : null;
  };

  function fitDistances(entry, focus, distance = point => point.gene) {
    const reference = entry.points.filter(p => p.tip !== entry.query && p.tip !== focus &&
      p.host > 0 && Number.isFinite(distance(p)));
    if (reference.length < 3) return null;
    const ratios = reference.map(p => distance(p) / p.host).sort((a, b) => a - b);
    const mid = Math.floor(ratios.length / 2);
    const slope = ratios.length % 2 ? ratios[mid] : (ratios[mid - 1] + ratios[mid]) / 2;
    if (!Number.isFinite(slope)) return null;
    const min = reference.reduce((bound, p) => Math.min(bound, p.host), Infinity);
    const max = reference.reduce((bound, p) => Math.max(bound, p.host), 0);
    return {slope, min, max, count: reference.length};
  }

  function modelFor(entry, rank, ranks, focus, metric, taxon, xmax, showFit) {
    const index = ranks.indexOf(rank);
    const host = taxonKey(entry.points.find(p => p.tip === entry.query), index);
    const blastp = metric === 'blastp';
    const distance = blastp ? point => blastpDistance(point, entry.query) : point => point.gene;
    const fit = fitDistances(entry, focus, distance);
    const groups = new Map();
    const points = [];
    const defaultUpper = entry.query_only ? 1 : entry.points.reduce((bound, p) => Math.max(bound, p.host), .001) * 1.035;
    const upper = xmax > 0 ? xmax : defaultUpper;
    for (const point of entry.points) {
      const isQuery = point.tip === entry.query;
      const key = taxonKey(point, index);
      if (!groups.has(key)) {
        const label = point.taxonomy[index] || 'Unclassified';
        groups.set(key, {key, label: label.replace(/^[a-z]__/, ''), color: color(key, host), count: 0});
      }
      if (!isQuery) groups.get(key).count++;
      if (point.host > upper || (!isQuery && taxon !== '*' && taxon !== key)) continue;
      const observed = distance(point);
      if (!Number.isFinite(observed)) continue;
      const expected = fit ? fit.slope * point.host : null;
      const residual = fit ? observed - expected : null;
      const ratio = expected > 0 ? observed / expected : null;
      const shown = metric === 'residual' ? residual : metric === 'ratio' ? ratio : observed;
      if (shown === null || !Number.isFinite(shown)) continue;
      points.push({...point, pident: isQuery ? 100 : point.pident, blastp_distance: blastpDistance(point, entry.query),
        expected, residual, ratio, shown, isQuery, isFocus: point.tip === focus, key});
    }
    return {entry, rank, fit, metric, upper, showFit, groups, points};
  }

  function svgFor(model) {
    const left = 88, right = 965, top = 91, bottom = 470, width = 1000;
    const baseline = model.metric === 'ratio' ? 1 : 0;
    const displayed = model.points.map(p => p.shown);
    const focal = model.points.find(p => p.isFocus);
    const curves = model.showFit && model.fit;
    const rawDistance = model.metric === 'gene' || model.metric === 'blastp';
    const ceiling = model.metric === 'blastp' ? 1 : Infinity;
    const focalFitInRange = focal && focal.expected <= ceiling;
    if (curves && rawDistance && focalFitInRange) displayed.push(focal.expected);
    let low = displayed.reduce((bound, value) => Math.min(bound, value), baseline);
    let high = displayed.reduce((bound, value) => Math.max(bound, value), baseline);
    const padding = Math.max(.001, (high - low) * .055);
    if (low < 0) low -= padding;
    high = model.entry.query_only ? 1 : Math.min(ceiling, high + padding);
    const x = value => left + value / model.upper * (right - left);
    const y = value => bottom - (value - low) / (high - low) * (bottom - top);
    const visible = new Set(model.points.map(p => p.key));
    const scored = model.points.filter(p => !p.isQuery && Number.isFinite(p.bitscore));
    const highestBitScore = scored.reduce((highest, p) => Math.max(highest, p.bitscore), -Infinity);
    const topKeys = new Set(scored.filter(p => p.bitscore === highestBitScore).map(p => p.key));
    const legend = [...model.groups.values()].filter(g => visible.has(g.key) && !model.entry.query_only)
      .sort((a, b) => Number(b.key === focal?.key) - Number(a.key === focal?.key) ||
        Number(topKeys.has(b.key)) - Number(topKeys.has(a.key)) || b.count - a.count || a.label.localeCompare(b.label))
      .slice(0, 12);
    const height = 555 + Math.ceil(legend.length / 4) * 22;
    const name = model.entry.gene || model.entry.product || model.entry.orf_id;
    let svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" role="img" aria-label="Host-tree distance versus ${escape(yLabels[model.metric])}"><rect width="100%" height="100%" fill="white"/><style>text{font-family:system-ui,sans-serif;fill:#192c37}text.note{fill:#47616d}</style>
<text x="${left}" y="26" font-size="18" font-weight="650">${escape(name)}</text>
<text x="${left}" y="49" class="note" font-size="13">${escape(model.entry.orf_id)} · Color by ${escape(rankNames[model.rank].toLowerCase())}</text>`;
    if (model.entry.query_only) {
      svg += `<text x="${left}" y="70" class="note" font-size="13">Query only · No eligible reference hits</text>`;
    } else if (focal) {
      const taxon = speciesName(focal);
      const label = taxon.length > 54 ? `${taxon.slice(0, 53)}…` : taxon;
      const ratio = focalFitInRange ? percentOfFit(focal) : '';
      const comparison = ratio ? ` · ${ratio} of fitted distance` : '';
      svg += `<text x="${left}" y="70" class="note" font-size="13">${focusLabel(model.entry, focal.tip)} (circled) · ${escape(label)}${comparison}</text>`;
    }
    for (let i = 0; i <= 5; i++) {
      const xv = model.upper * i / 5;
      const yv = low + (high - low) * i / 5;
      svg += `<path d="M ${x(xv)} ${top} V ${bottom} M ${left} ${y(yv)} H ${right}" stroke="#dce6eb"/>
<text x="${x(xv)}" y="${bottom + 19}" text-anchor="middle" font-size="12">${fmt(xv)}</text>
<text x="${left - 9}" y="${y(yv) + 4}" text-anchor="end" font-size="12">${fmt(yv)}</text>`;
    }
    if (curves) {
      if (rawDistance) {
        const rightmost = model.fit.slope > 0 ? Math.min(model.upper, high / model.fit.slope) : model.upper;
        const end = Math.min(rightmost, model.fit.max);
        const start = Math.min(end, model.fit.min);
        const line = (a, b, dash) => `<path d="M ${x(a)} ${y(model.fit.slope*a)} L ${x(b)} ${y(model.fit.slope*b)}" stroke="#203642" stroke-width="1.8" ${dash ? 'stroke-dasharray="6 4"' : ''}/>`;
        svg += line(0, start, true) + line(start, end, false);
        if (end < rightmost) svg += line(end, rightmost, true);
      } else {
        svg += `<path d="M ${left} ${y(baseline)} H ${right}" stroke="#546d7a" stroke-dasharray="6 4"/>`;
      }
    }
    svg += `<path d="M ${left} ${top} V ${bottom} H ${right}" stroke="#203642" fill="none"/>
<text x="${(left+right)/2}" y="${bottom+51}" text-anchor="middle" font-size="15">Host-tree patristic distance</text>
<text x="21" y="${(top+bottom)/2}" transform="rotate(-90 21 ${(top+bottom)/2})" text-anchor="middle" font-size="15">${escape(yLabels[model.metric])}</text>`;
    if (curves && focalFitInRange) {
      const nx = x(focal.host);
      const fitted = rawDistance ? focal.expected : baseline;
      const fittedY = y(Math.min(high, fitted));
      svg += `<path d="M ${nx} ${fittedY} V ${y(focal.shown)}" stroke="#a64431" stroke-dasharray="2 3" stroke-width="1.35"/>`;
      if (fitted <= high) svg += `<circle cx="${nx}" cy="${fittedY}" r="4.4" fill="white" stroke="#a64431"/>`;
    }
    const points = [...model.points].sort((a, b) => Number(a.isFocus)-Number(b.isFocus));
    points.forEach((p, i) => {
      const mark = p.isFocus ? `${focusLabel(model.entry, p.tip)} · ` : '';
      const best = !p.isQuery && p.bitscore === highestBitScore ? ` · Top bit score ${fmt(p.bitscore)}` : '';
      const tipInfo = `${mark}${p.genome} · ${p.taxonomy.filter(Boolean).join(';')} · Host ${fmt(p.host)} · ${yLabels[model.metric]} ${fmt(p.shown)}${best}`;
      const fill = p.isQuery ? 'white' : model.groups.get(p.key).color;
      const center = `cx="${x(p.host)}" cy="${y(p.shown)}"`;
      if (p.isFocus) svg += `<circle ${center} r="9.5" fill="white" stroke="#a64431" stroke-width="2.4" pointer-events="none"/>`;
      svg += `<circle tabindex="0" aria-label="${escape(tipInfo)}" data-point="${i}" ${center} r="${p.isFocus ? 5.9 : 4.3}" fill="${fill}" stroke="${p.isQuery ? '#344f60' : 'white'}"><title>${escape(tipInfo)}</title></circle>`;
    });
    legend.forEach((g,i) => {
      const lx = left + (i % 4) * 218, ly = 554 + Math.floor(i/4)*22;
      const label = g.label.length > 24 ? g.label.slice(0, 23) + '…' : g.label;
      const top = topKeys.has(g.key) ? ' font-weight="650"' : '';
      svg += `<circle cx="${lx}" cy="${ly-5}" r="4" fill="${g.color}"/><text x="${lx+12}" y="${ly}" font-size="12"${top}>${escape(label)}<title>${escape(g.key)}</title></text>`;
    });
    if (!points.length) svg += `<text x="${(left+right)/2}" y="${(top+bottom)/2}" text-anchor="middle">No points to display</text>`;
    return {svg: svg + '</svg>', points, hasBitScores: topKeys.size > 0};
  }

  function pointsTsv(points, metric = 'gene') {
    const fields = ['tip', 'genome', 'taxonomy', 'host', 'gene', 'expected', 'residual', 'ratio', 'isQuery', 'isFocus',
      'bitscore', 'normalized_bitscore', 'pident', 'blastp_distance', 'y_axis', 'plotted_y'];
    const rows = points.map(point => {
      const row = {...point, taxonomy: point.taxonomy.join(';'), y_axis: metric, plotted_y: point.shown};
      return fields.map(field => row[field] ?? '').join('\t');
    });
    return [fields.join('\t'), ...rows].join('\n') + '\n';
  }

  // Page banner for the gene's prediction, e.g. "HGT (limited support)" → HGT candidate · limited support.
  function callTitle(prediction) {
    const label = prediction || 'Unknown';
    const detail = (label.match(/\(([^)]*)\)\s*$/) || [])[1] || '';
    if (label.startsWith('HGT')) return {kind: 'hgt', title: 'HGT candidate', detail};
    if (label.startsWith('Orthologous')) return {kind: 'ortholog', title: 'Ortholog candidate', detail};
    return {kind: 'unknown', title: 'Unknown (unresolved)', detail: ''};
  }

  if (typeof module !== 'undefined') module.exports = {fitDistances, modelFor, svgFor, pointsTsv, callTitle};
  if (typeof document === 'undefined') return;

  const el = id => document.getElementById(id);
  const genes = el('gene'), ranks = el('rank'), taxon = el('taxon'), focus = el('focus');
  const metric = el('metric'), blastpOption = metric.querySelector('option[value="blastp"]');
  let shown;
  const entry = () => payload.entries[genes.selectedIndex];
  const add = (select, label, value) => select.add(new Option(label, value));
  for (const item of payload.entries) add(genes, `${item.orf_id} · ${item.gene || item.product || 'Unnamed gene'}`, item.orf_id);
  for (const rank of payload.ranks.slice(1)) add(ranks, rankNames[rank], rank);
  ranks.value = 'genus';
  const params = new URLSearchParams(location.search);
  if (payload.entries.some(e => e.orf_id === params.get('orf'))) genes.value = params.get('orf');
  if (Object.hasOwn(yLabels, params.get('metric'))) metric.value = params.get('metric');

  function populateTaxa() {
    taxon.replaceChildren();
    add(taxon, 'All taxa', '*');
    const groups = modelFor(entry(), ranks.value, payload.ranks, '', metric.value, '*', null, false).groups;
    for (const g of [...groups.values()].sort((a,b) => a.label.localeCompare(b.label))) {
      if (g.count) add(taxon, `${g.label} (${g.count})`, g.key);
    }
  }

  function populateGene() {
    focus.replaceChildren();
    add(focus, 'None', '');
    const item = entry();
    const coverage = item.coverage_fallback ? ' · 50% RBH fallback' : '';
    el('prediction').textContent = `Prediction · ${item.prediction || 'Unknown'}${coverage}`;
    const call = callTitle(item.prediction);
    const banner = el('call-banner');
    banner.dataset.call = call.kind;
    banner.replaceChildren(call.title);
    if (call.detail) {
      const small = document.createElement('small');
      small.textContent = call.detail;
      banner.append(small);
    }
    banner.hidden = false;
    document.title = `${call.title} · ${item.gene || item.orf_id} (${item.orf_id}) · HGT_Finder`;
    const hgtNotes = el('hgt-notes');
    hgtNotes.textContent = item.hgt_note || '';
    hgtNotes.hidden = !item.hgt_note;
    const annotation = el('mobile-annotation');
    annotation.hidden = !(item.is_transposon || item.phage);
    annotation.textContent = `IS / transposon · ${item.is_transposon || 'None detected'} | Phage evidence · ${item.phage || 'None detected'}`;
    for (const p of item.points.filter(p => p.tip !== item.query).sort((a,b) => a.host-b.host)) {
      const auto = isAutoFocus(item, p.tip) ? ' (automatic)' : '';
      add(focus, `${speciesName(p)} [${p.tip}]${auto}`, p.tip);
    }
    focus.value = item.focus || '';
    const hasGeneDistance = item.points.some(p => p.tip !== item.query && Number.isFinite(p.gene));
    const hasIdentity = item.query_only || item.points.some(p => p.tip !== item.query && blastpDistance(p, item.query) !== null);
    const canFitGeneDistance = hasGeneDistance && item.points.filter(p => p.tip !== item.query && Number.isFinite(p.gene)).length >= 4;
    for (const option of metric.options) {
      option.disabled = option.value === 'blastp' ? !hasIdentity :
        option.value === 'gene' ? !hasGeneDistance : !canFitGeneDistance;
    }
    blastpOption.textContent = hasIdentity ? 'BLASTP p-distance' : 'BLASTP p-distance (identity unavailable)';
    if (metric.selectedOptions[0]?.disabled) metric.value = hasGeneDistance ? 'gene' : 'blastp';
    focus.disabled = Boolean(item.query_only);
    taxon.disabled = Boolean(item.query_only);
    el('tree-unavailable').hidden = hasGeneDistance;
    el('focus-key').textContent = item.query_only
      ? 'The open circle shows the query at host distance 0 and BLASTP p-distance 0.'
      : hasGeneDistance
      ? 'The ring marks the closest reference in the gene tree. Select a point to change the highlighted reference.'
      : 'The ring marks the reference with the highest BLASTP identity. Select a point to change the highlighted reference.';
    el('xmax').value = '';
    populateTaxa();
    render();
  }

  function renderTree(item) {
    const treeLink = el('gene-tree');
    treeLink.hidden = !item.tree_page;
    if (item.tree_page) {
      const suffix = ranks.value === 'genus' ? '' : `?rank=${encodeURIComponent(ranks.value)}`;
      treeLink.setAttribute('href', item.tree_page + suffix);
    } else {
      treeLink.removeAttribute('href');
    }
    const layout = item.tree_layout;
    el('inline-tree').hidden = !layout;
    el('tree-key').textContent = layout ? treeNote(layout) : '';
    el('tree-plot').innerHTML = layout ? treeSvg(item, payload.ranks.indexOf(ranks.value), focus.value) : '';
  }

  function detail(point) {
    if (!point) return;
    const aboveRange = metric.value === 'blastp' && point.expected > 1;
    const fitted = point.expected === null ? '' : aboveRange ? ' · Linear fit exceeds 1' :
      ` · Fitted ${fmt(point.expected)} · Residual ${fmt(point.residual)}`;
    const ratio = point.isFocus && !aboveRange ? percentOfFit(point) : '';
    const score = !point.isQuery && Number.isFinite(point.bitscore) ? ` · Bit score ${fmt(point.bitscore)}` : '';
    const normalized = !point.isQuery && Number.isFinite(point.normalized_bitscore)
      ? ` · Bit score / query self ${fmt(point.normalized_bitscore)}` : '';
    const query = entry().points.find(p => p.tip === entry().query);
    const genus = taxonKey(point, 5), queryGenus = taxonKey(query, 5);
    const genusNote = !point.isQuery && genus && queryGenus
      ? (genus === queryGenus ? ' · Same genus as query' : ' · Different genus from query') : '';
    const role = point.isFocus ? `${focusLabel(entry(), point.tip)}  ·  ` : '';
    const name = point.isQuery ? 'Query' : speciesName(point);
    const identity = point.blastp_distance === null ? '' :
      ` · BLASTP p-distance ${fmt(point.blastp_distance)} (${fmt(point.pident)}% identity)`;
    const geneDistance = Number.isFinite(point.gene) ? ` · Gene distance ${fmt(point.gene)}` : '';
    el('details').textContent = `${role}${name} [${point.tip}]${genusNote} · Host distance ${fmt(point.host)}${geneDistance}${identity}${fitted}${ratio ? ` (${ratio} of fitted distance)` : ''}${normalized}${score}`;
  }

  function render() {
    const model = modelFor(entry(), ranks.value, payload.ranks, focus.value, metric.value,
                           taxon.value, el('xmax').valueAsNumber, el('fit').checked);
    shown = svgFor(model);
    el('fit').disabled = !model.fit;
    el('plot').innerHTML = shown.svg;
    el('legend-key').hidden = !shown.hasBitScores;
    const info = model.fit ? `${model.fit.count} used for fit · Slope ${fmt(model.fit.slope)}` : 'The fit needs at least three references with positive host distances.';
    const references = model.entry.points.filter(p => p.tip !== model.entry.query);
    const withoutIdentity = model.metric === 'blastp' ? references.filter(p => blastpDistance(p, model.entry.query) === null).length : 0;
    const missing = withoutIdentity ? ` · ${withoutIdentity} missing BLASTP identity` : '';
    el('stats').textContent = model.entry.query_only ? '0 eligible reference hits · Query only'
      : `${references.length} references · ${shown.points.filter(p => !p.isQuery).length} shown · ${info}${missing}`;
    el('distance-key').hidden = model.metric !== 'blastp';
    const focal = shown.points.find(p => p.isFocus);
    el('details').textContent = focus.value && !focal ? 'The selected reference is outside the current view.' : 'Hover over a point to see its distances.';
    detail(model.entry.query_only ? shown.points.find(p => p.isQuery) : focal);
    renderTree(model.entry);
  }

  function selectPoint(event) {
    const i = event.target.dataset.point;
    if (i !== undefined) detail(shown.points[Number(i)]);
  }
  el('plot').onmouseover = selectPoint;
  el('plot').onfocusin = selectPoint;
  el('plot').onclick = event => {
    const point = shown.points[Number(event.target.dataset.point)];
    if (point && !point.isQuery) {
      focus.value = point.tip;
      render();
    }
  };
  genes.onchange = populateGene;
  ranks.onchange = () => { populateTaxa(); render(); };
  for (const id of ['metric', 'focus', 'taxon', 'xmax', 'fit']) el(id).onchange = render;
  function download(content, type, suffix) {
    const url = URL.createObjectURL(new Blob([content], {type}));
    const link = document.createElement('a');
    link.href = url;
    const name = metric.value === 'gene' ? 'branch_distances' : `${metric.value}_distance`;
    link.download = `${entry().orf_id}_${name}.${suffix}`;
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  el('svg').onclick = () => download(shown.svg, 'image/svg+xml', 'svg');
  el('tsv').onclick = () => download(pointsTsv(shown.points, metric.value), 'text/tab-separated-values', 'tsv');
  populateGene();
}());
