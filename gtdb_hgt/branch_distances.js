(function () {
  'use strict';
  const rankNames = {domain: 'Domain', phylum: 'Phylum', class: 'Class', order: 'Order', family: 'Family', genus: 'Genus', species: 'Species'};
  const yLabels = {gene: 'Gene-tree patristic distance', residual: 'Observed − fitted distance', ratio: 'Observed / fitted distance'};
  const fmt = n => Number(n.toPrecision(4)).toString();
  const escape = text => String(text).replace(/[&<>"']/g, ch => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[ch]));
  const speciesName = point => point.taxonomy[6]?.replace(/^s__/, '') || point.genome;
  const isAutoFocus = (entry, tip) => entry.focus === tip && entry.focus_source === 'nearest_gene_distance';
  const focusLabel = (entry, tip) => isAutoFocus(entry, tip) ? 'Closest in gene tree' : 'Selected reference';
  const percentOfFit = point => Number.isFinite(point.ratio) ? `${fmt(100 * point.ratio)}%` : '';

  function fitDistances(entry, focus) {
    const reference = entry.points.filter(p => p.tip !== entry.query && p.tip !== focus && p.host > 0);
    if (reference.length < 3) return null;
    const ratios = reference.map(p => p.gene / p.host).sort((a, b) => a - b);
    const mid = Math.floor(ratios.length / 2);
    const slope = ratios.length % 2 ? ratios[mid] : (ratios[mid - 1] + ratios[mid]) / 2;
    if (!Number.isFinite(slope)) return null;
    const min = reference.reduce((bound, p) => Math.min(bound, p.host), Infinity);
    const max = reference.reduce((bound, p) => Math.max(bound, p.host), 0);
    return {slope, min, max, count: reference.length};
  }

  function taxonKey(point, index) {
    return point.taxonomy[index] ? point.taxonomy.slice(0, index + 1).join(';') : '';
  }

  function color(key, host) {
    if (!key) return '#85959b';
    if (key === host) return '#226e8e';
    let hash = 2166136261;
    for (const ch of key) hash = Math.imul(hash ^ ch.codePointAt(0), 16777619) >>> 0;
    return `hsl(${hash % 360}, ${55 + (hash >>> 8) % 22}%, ${35 + (hash >>> 16) % 17}%)`;
  }

  function modelFor(entry, rank, ranks, focus, metric, taxon, xmax, showFit) {
    const index = ranks.indexOf(rank);
    const host = taxonKey(entry.points.find(p => p.tip === entry.query), index);
    const fit = fitDistances(entry, focus);
    const groups = new Map();
    const points = [];
    const upper = xmax > 0 ? xmax : entry.points.reduce((bound, p) => Math.max(bound, p.host), .001) * 1.035;
    for (const point of entry.points) {
      const isQuery = point.tip === entry.query;
      const key = taxonKey(point, index);
      if (!groups.has(key)) {
        const label = point.taxonomy[index] || 'Unclassified';
        groups.set(key, {key, label: label.replace(/^[a-z]__/, ''), color: color(key, host), count: 0});
      }
      if (!isQuery) groups.get(key).count++;
      if (point.host > upper || (!isQuery && taxon !== '*' && taxon !== key)) continue;
      const expected = fit ? fit.slope * point.host : null;
      const residual = fit ? point.gene - expected : null;
      const ratio = expected > 0 ? point.gene / expected : null;
      const shown = {gene: point.gene, residual, ratio}[metric];
      if (shown === null || !Number.isFinite(shown)) continue;
      points.push({...point, expected, residual, ratio, shown, isQuery, isFocus: point.tip === focus, key});
    }
    return {entry, rank, fit, metric, upper, showFit, groups, points};
  }

  function svgFor(model) {
    const left = 88, right = 965, top = 91, bottom = 470, width = 1000;
    const baseline = model.metric === 'ratio' ? 1 : 0;
    const displayed = model.points.map(p => p.shown);
    const focal = model.points.find(p => p.isFocus);
    const curves = model.showFit && model.fit;
    if (curves && model.metric === 'gene' && focal) displayed.push(focal.expected);
    let low = displayed.reduce((bound, value) => Math.min(bound, value), baseline);
    let high = displayed.reduce((bound, value) => Math.max(bound, value), baseline);
    const padding = Math.max(.001, (high - low) * .055);
    if (low < 0) low -= padding;
    high += padding;
    const x = value => left + value / model.upper * (right - left);
    const y = value => bottom - (value - low) / (high - low) * (bottom - top);
    const visible = new Set(model.points.map(p => p.key));
    const legend = [...model.groups.values()].filter(g => visible.has(g.key))
      .sort((a, b) => b.count - a.count || a.label.localeCompare(b.label)).slice(0, 12);
    if (focal && !legend.some(g => g.key === focal.key)) legend[11] = model.groups.get(focal.key);
    const height = 555 + Math.ceil(legend.length / 4) * 22;
    const name = model.entry.gene || model.entry.product || model.entry.orf_id;
    let svg = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" role="img" aria-label="Host and gene tree branch-length comparison"><rect width="100%" height="100%" fill="white"/><style>text{font-family:system-ui,sans-serif;fill:#192c37}text.note{fill:#47616d}</style>
<text x="${left}" y="26" font-size="18" font-weight="650">${escape(name)}</text>
<text x="${left}" y="49" class="note" font-size="13">${escape(model.entry.orf_id)} · Color by ${escape(rankNames[model.rank].toLowerCase())}</text>`;
    if (focal) {
      const taxon = speciesName(focal);
      const label = taxon.length > 54 ? `${taxon.slice(0, 53)}…` : taxon;
      const ratio = percentOfFit(focal);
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
      if (model.metric === 'gene') {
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
    if (curves && focal) {
      const nx = x(focal.host);
      const fittedY = y(model.metric === 'gene' ? focal.expected : baseline);
      svg += `<path d="M ${nx} ${fittedY} V ${y(focal.shown)}" stroke="#a64431" stroke-dasharray="2 3" stroke-width="1.35"/>
<circle cx="${nx}" cy="${fittedY}" r="4.4" fill="white" stroke="#a64431"/>`;
    }
    const points = [...model.points].sort((a, b) => Number(a.isFocus)-Number(b.isFocus));
    points.forEach((p, i) => {
      const mark = p.isFocus ? `${focusLabel(model.entry, p.tip)} · ` : '';
      const tipInfo = `${mark}${p.genome} · ${p.taxonomy.filter(Boolean).join(';')} · Host ${fmt(p.host)}, gene ${fmt(p.gene)}`;
      const fill = p.isQuery ? 'white' : model.groups.get(p.key).color;
      const center = `cx="${x(p.host)}" cy="${y(p.shown)}"`;
      if (p.isFocus) svg += `<circle ${center} r="9.5" fill="white" stroke="#a64431" stroke-width="2.4" pointer-events="none"/>`;
      svg += `<circle tabindex="0" aria-label="${escape(tipInfo)}" data-point="${i}" ${center} r="${p.isFocus ? 5.9 : 4.3}" fill="${fill}" stroke="${p.isQuery ? '#344f60' : 'white'}"><title>${escape(tipInfo)}</title></circle>`;
    });
    legend.forEach((g,i) => {
      const lx = left + (i % 4) * 218, ly = 554 + Math.floor(i/4)*22;
      const label = g.label.length > 24 ? g.label.slice(0, 23) + '…' : g.label;
      svg += `<circle cx="${lx}" cy="${ly-5}" r="4" fill="${g.color}"/><text x="${lx+12}" y="${ly}" font-size="12">${escape(label)}<title>${escape(g.key)}</title></text>`;
    });
    if (!points.length) svg += `<text x="${(left+right)/2}" y="${(top+bottom)/2}" text-anchor="middle">No points to display</text>`;
    return {svg: svg + '</svg>', points};
  }

  function pointsTsv(points) {
    const fields = ['tip', 'genome', 'taxonomy', 'host', 'gene', 'expected', 'residual', 'ratio', 'isQuery', 'isFocus', 'bitscore'];
    const rows = points.map(p => fields.map(f => f === 'taxonomy' ? p[f].join(';') : (p[f] ?? '')).join('\t'));
    return [fields.join('\t'), ...rows].join('\n') + '\n';
  }

  if (typeof module !== 'undefined') module.exports = {fitDistances, modelFor, svgFor, pointsTsv};
  if (typeof document === 'undefined') return;

  const el = id => document.getElementById(id);
  const genes = el('gene'), ranks = el('rank'), taxon = el('taxon'), focus = el('focus');
  let shown;
  const entry = () => payload.entries[genes.selectedIndex];
  const add = (select, label, value) => select.add(new Option(label, value));
  for (const item of payload.entries) add(genes, `${item.orf_id} · ${item.gene || item.product || 'Unnamed gene'}`, item.orf_id);
  for (const rank of payload.ranks.slice(1)) add(ranks, rankNames[rank], rank);
  ranks.value = 'genus';
  const params = new URLSearchParams(location.search);
  if (payload.entries.some(e => e.orf_id === params.get('orf'))) genes.value = params.get('orf');

  function populateTaxa() {
    taxon.replaceChildren();
    add(taxon, 'All taxa', '*');
    const groups = modelFor(entry(), ranks.value, payload.ranks, '', 'gene', '*', null, false).groups;
    for (const g of [...groups.values()].sort((a,b) => a.label.localeCompare(b.label))) {
      if (g.count) add(taxon, `${g.label} (${g.count})`, g.key);
    }
  }

  function populateGene() {
    focus.replaceChildren();
    add(focus, 'None', '');
    const item = entry();
    for (const p of item.points.filter(p => p.tip !== item.query).sort((a,b) => a.host-b.host)) {
      const auto = isAutoFocus(item, p.tip) ? ' (automatic)' : '';
      add(focus, `${speciesName(p)} [${p.tip}]${auto}`, p.tip);
    }
    focus.value = item.focus || '';
    const tree = el('gene-tree');
    tree.hidden = !item.tree_page;
    if (item.tree_page) tree.setAttribute('href', item.tree_page);
    else tree.removeAttribute('href');
    el('xmax').value = '';
    populateTaxa();
    render();
  }

  function detail(point) {
    if (!point) return;
    const fitted = point.expected === null ? '' : ` · Fitted ${fmt(point.expected)} · Residual ${fmt(point.residual)}`;
    const ratio = point.isFocus ? percentOfFit(point) : '';
    const score = !point.isQuery && Number.isFinite(point.bitscore) ? ` · Bit score ${fmt(point.bitscore)}` : '';
    const query = entry().points.find(p => p.tip === entry().query);
    const genus = taxonKey(point, 5), queryGenus = taxonKey(query, 5);
    const genusNote = !point.isQuery && genus && queryGenus
      ? (genus === queryGenus ? ' · Same genus as query' : ' · Different genus from query') : '';
    const role = point.isFocus ? `${focusLabel(entry(), point.tip)}  ·  ` : '';
    const name = point.isQuery ? 'Query' : speciesName(point);
    el('details').textContent = `${role}${name} [${point.tip}]${genusNote} · Host distance ${fmt(point.host)} · Gene distance ${fmt(point.gene)}${fitted}${ratio ? ` (${ratio} of fitted distance)` : ''}${score}`;
  }

  function render() {
    const model = modelFor(entry(), ranks.value, payload.ranks, focus.value, el('metric').value,
                           taxon.value, el('xmax').valueAsNumber, el('fit').checked);
    shown = svgFor(model);
    el('plot').innerHTML = shown.svg;
    const info = model.fit ? `${model.fit.count} used for fit · Slope ${fmt(model.fit.slope)}` : 'The fit needs at least three references with positive host distances.';
    el('stats').textContent = `${model.entry.points.length-1} references · ${shown.points.filter(p => !p.isQuery).length} shown · ${info}`;
    const focal = shown.points.find(p => p.isFocus);
    el('details').textContent = focus.value && !focal ? 'The selected reference is outside the current view.' : 'Hover over a point to see its distances.';
    detail(focal);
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
    link.download = `${entry().orf_id}_branch_distances.${suffix}`;
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  el('svg').onclick = () => download(shown.svg, 'image/svg+xml', 'svg');
  el('tsv').onclick = () => download(pointsTsv(shown.points), 'text/tab-separated-values', 'tsv');
  populateGene();
}());
