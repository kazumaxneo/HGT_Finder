(function () {
  'use strict';

  function geneBounds(gene, length) {
    if (gene.origin_parts) {
      const parts = gene.origin_parts;
      // Use the largest gap between CDS parts as the portion outside the locus.
      let afterGap = 1;
      for (let i = 2; i < parts.length; i++) {
        if (parts[i][0] - parts[i - 1][1] > parts[afterGap][0] - parts[afterGap - 1][1]) afterGap = i;
      }
      const from = Math.max(1, parts[afterGap][0] - 1000);
      const to = Math.min(length, parts[afterGap - 1][1] + 1000);
      return from > to ? [from, to] : [1, length];
    }
    return [Math.max(1, gene.start - 1000), Math.min(length, gene.end + 1000)];
  }

  function windowsInView(values, size, step, from, to) {
    const first = (size + 1) / 2;
    const start = Math.max(0, Math.ceil((from - first) / step));
    const end = Math.min(values.length - 1, Math.floor((to - first) / step));
    const points = [];
    for (let i = start; i <= end; i++) points.push([first + step * i, values[i]]);
    return points;
  }

  if (typeof module !== 'undefined') module.exports = {geneBounds, windowsInView};
  if (typeof document === 'undefined') return;

  const el = id => document.getElementById(id);
  const data = JSON.parse(el('genome-track-data').textContent);
  const byContig = new Map();
  for (const orf of data.orfs) {
    if (!byContig.has(orf.contig)) byContig.set(orf.contig, []);
    byContig.get(orf.contig).push(orf);
  }
  const orfsById = new Map(data.orfs.map(orf => [orf.orf_id, orf]));
  const trackElements = [...document.querySelectorAll('[data-genome-track]')];
  const int = n => Math.round(n).toLocaleString('en-US');
  const genomeBP = bp => bp > view.length ? Math.max(1, bp - view.length) : bp;
  const number = (n, decimals = 3) => Number.isFinite(n) ? n.toFixed(decimals) : 'NA';
  const middle = gene => (gene.start + gene.end) / 2;
  const selectedContig = () => el('contig').value;
  const contigDNA = () => data.composition?.contigs[selectedContig()];
  const contigORFs = () => byContig.get(selectedContig()) ?? [];
  const contigLength = () => contigDNA()?.length ?? contigORFs().reduce((end, gene) => Math.max(end, gene.end), 0);
  let selected = null;
  let visibleGenes = [];
  let view = null;

  function scaleCanvas(element, low, high, digits) {
    const canvas = element.querySelector('canvas');
    const dpr = window.devicePixelRatio || 1;
    const width = canvas.clientWidth;
    const height = canvas.clientHeight;
    canvas.width = width * dpr;
    canvas.height = height * dpr;
    const ctx = canvas.getContext('2d');
    ctx.scale(dpr, dpr);
    const left = 66, right = Math.max(left + 1, width - 18), top = 14, bottom = height - 29;
    const x = bp => left + (bp - view.from) / (view.to - view.from) * (right - left);
    const y = value => bottom - (value - low) / (high - low) * (bottom - top);
    ctx.font = '12px system-ui';
    ctx.fillStyle = '#47616d';
    ctx.textAlign = 'right';
    ctx.strokeStyle = '#e0e8ed';
    for (let i = 0; i <= 4; i++) {
      const value = low + (high - low) * i / 4;
      ctx.beginPath();
      ctx.moveTo(left, y(value));
      ctx.lineTo(right, y(value));
      ctx.stroke();
      ctx.fillText(number(value, digits), left - 8, y(value) + 4);
    }
    for (let i = 0; i <= 4; i++) {
      const bp = view.from + (view.to - view.from) * i / 4;
      ctx.textAlign = i === 0 ? 'left' : i === 4 ? 'right' : 'center';
      if (width > 430 || i === 0 || i === 4) ctx.fillText(int(genomeBP(bp)) + (i === 4 ? ' bp' : ''), x(bp), bottom + 20);
    }
    ctx.save();
    ctx.beginPath();
    ctx.rect(left, top, right - left, bottom - top);
    ctx.clip();
    return {ctx, x, y, top, bottom, left, right, canvas};
  }

  function spans(axis) {
    const {ctx, x, top, bottom} = axis;
    function shade(start, end) {
      for (const {from, to, offset} of view.sections) {
        if (start > to || end < from) continue;
        const left = x(Math.max(start, from) + offset);
        const right = x(Math.min(end, to) + offset);
        ctx.fillRect(left, top, Math.max(1, right - left), bottom - top);
      }
    }
    ctx.fillStyle = 'rgba(223, 157, 37, .11)';
    for (const [contig, start, end] of data.regions) {
      if (contig === view.contig) shade(start, end);
    }
    if (selected?.contig === view.contig) {
      ctx.fillStyle = 'rgba(41, 96, 155, .15)';
      const parts = selected.origin_parts || (selected.chart_excluded ? [] : [[selected.start, selected.end]]);
      for (const [start, end] of parts) shade(start, end);
    }
  }

  function horizontal(axis, value, color, dash) {
    const {ctx, left, right, y} = axis;
    if (!Number.isFinite(value)) return;
    ctx.strokeStyle = color;
    ctx.setLineDash(dash);
    ctx.beginPath();
    ctx.moveTo(left, y(value));
    ctx.lineTo(right, y(value));
    ctx.stroke();
    ctx.setLineDash([]);
  }

  function line(axis, series, color) {
    const {ctx, x, y} = axis;
    ctx.strokeStyle = color;
    ctx.lineWidth = 1.6;
    ctx.beginPath();
    let continuation = false;
    for (const [bp, value] of series) {
      if (value === null) { continuation = false; continue; }
      if (continuation) ctx.lineTo(x(bp), y(value));
      else ctx.moveTo(x(bp), y(value));
      continuation = true;
    }
    ctx.stroke();
    if (series.filter(p => p[1] !== null).length === 1) {
      const [bp, value] = series.find(p => p[1] !== null);
      ctx.fillStyle = color;
      ctx.fillRect(x(bp) - 2, y(value) - 2, 4, 4);
    }
  }

  function drawScores(element) {
    const [low, high] = visibleGenes.reduce(([a, b], gene) => {
      const values = [gene.orf_score, gene.window_score].filter(Number.isFinite);
      return [Math.min(a, ...values), Math.max(b, ...values)];
    }, [-.2, Math.max(.4, data.threshold)]);
    const padding = (high - low) * .05;
    const axis = scaleCanvas(element, low - padding, high + padding, 2);
    spans(axis);
    horizontal(axis, data.threshold, '#b67a20', [5, 4]);
    const {ctx, x, y} = axis;
    ctx.fillStyle = '#7891a4';
    ctx.beginPath();
    for (const gene of visibleGenes) {
      if (!Number.isFinite(gene.orf_score)) continue;
      ctx.moveTo(x(middle(gene)) + 2, y(gene.orf_score));
      ctx.arc(x(middle(gene)), y(gene.orf_score), 2, 0, 2 * Math.PI);
    }
    ctx.fill();
    const average = [];
    let previous = null;
    for (const gene of visibleGenes) {
      if (previous && (gene.offset !== previous.offset || gene.start - previous.end - 1 > data.max_gap)) {
        average.push([middle(gene), null]);
      }
      average.push([middle(gene), gene.window_score]);
      previous = gene;
    }
    line(axis, average, '#1573a3');
    ctx.restore();
    return axis;
  }

  function drawComposition(element, dna, size) {
    const metric = element.dataset.genomeTrack;
    const window = dna?.windows[size];
    const isGC = metric === 'gc';
    const series = window ? view.sections.flatMap(({from, to, offset}) => {
      const points = windowsInView(window[metric], size, window.step, from, to);
      return offset ? [[offset, null], ...points.map(([bp, value]) => [bp + offset, value])] : points;
    }) : [];
    const valid = series.map(p => p[1]).filter(Number.isFinite);
    const band = isGC ? window?.gc_band : null;
    const limits = [isGC ? dna?.gc : window?.delta_upper, ...(band ?? []), ...valid].filter(Number.isFinite);
    const low = limits.reduce((a, b) => Math.min(a, b), isGC ? 100 : 0);
    const high = limits.reduce((a, b) => Math.max(a, b), 0);
    const padding = Math.max(isGC ? 1 : .01, (high - low) * .08);
    const min = isGC && limits.length ? Math.max(0, low - padding) : 0;
    const max = limits.length ? (isGC ? Math.min(100, high + padding) : high + padding) : (isGC ? 100 : .2);
    const axis = scaleCanvas(element, min, max, isGC ? 1 : 2);
    const {ctx, left, right, top, y} = axis;
    if (band) {
      ctx.fillStyle = '#edf2f5';
      ctx.fillRect(left, y(band[1]), right - left, y(band[0]) - y(band[1]));
    }
    spans(axis);
    if (isGC) horizontal(axis, dna?.gc, '#637985', [4, 3]);
    else horizontal(axis, window?.delta_upper, '#987ca5', [4, 3]);
    line(axis, series, isGC ? '#058178' : '#77408e');
    if (!valid.length) {
      ctx.fillStyle = '#47616d';
      ctx.textAlign = 'left';
      ctx.fillText(dna ? 'No windows in this range.' : 'No DNA sequence is available for this contig.', left + 10, top + 22);
    }
    ctx.restore();
    return axis;
  }

  function draw() {
    const size = Number(el('track-window')?.value);
    const from = el('from').valueAsNumber, to = el('to').valueAsNumber;
    const dna = contigDNA();
    const length = contigLength();
    const wrapped = from > to && dna?.circular;
    if (!Number.isInteger(from) || !Number.isInteger(to) || from < 1 || from > length ||
        to < 1 || to > length || (!wrapped && to <= from)) {
      el('view-location').textContent = `Set a range between 1 and ${int(length)} bp.`;
      return;
    }
    const sections = wrapped ? [{from, to: length, offset: 0}, {from: 1, to, offset: length}] : [{from, to, offset: 0}];
    view = {contig: selectedContig(), from, to: to + (wrapped ? length : 0), size, length, sections};
    visibleGenes = sections.flatMap(({from, to, offset}) => contigORFs()
      .filter(gene => !gene.chart_excluded && !gene.origin_parts && gene.start <= to && gene.end >= from)
      .map(gene => offset ? {...gene, start: gene.start + offset, end: gene.end + offset, offset} : gene));
    const locus = selected ? (selected.origin_parts || [[selected.start, selected.end]])
      .map(([start, end]) => `${int(start)}–${int(end)}`).join(' + ') : '';
    const latest = selected ? `${selected.gene || selected.orf_id} (${locus} bp) · ` : '';
    const range = wrapped ? `${int(from)}–${int(length)} + 1–${int(to)}` : `${int(from)}–${int(to)}`;
    el('view-location').textContent = `${latest}${view.contig}  ${range} bp`;
    const status = el('selected-gene-status');
    const unavailable = {insufficient_references: 'Too few retained references for a gene tree',
      no_query_sequence: 'Query sequence unavailable for tree inference', tree_failed: 'Gene-tree inference failed'};
    status.hidden = !selected;
    status.textContent = selected
      ? [`Prediction · ${selected.prediction}`, unavailable[selected.tree_status]].filter(Boolean).join(' · ') : '';
    if (size) el('window-summary').textContent = `${int(size)} bp window · ${int(size / 4)} bp step` +
        (dna?.gc != null ? ` · Contig GC ${number(dna.gc, 2)}%` : '');
    for (const element of trackElements) {
      const axis = element.dataset.genomeTrack === 'score' ? drawScores(element) : drawComposition(element, dna, size);
      element.axis = axis;
      element.querySelector('.track-cursor').hidden = true;
    }
    el('hover').textContent = 'Hover over a plot to read values at the same coordinate across tracks.';
  }

  function extent() {
    selected = null;
    const length = contigLength();
    el('from').max = el('to').max = length;
    el('from').value = 1;
    el('to').value = length;
    draw();
  }

  function zoomToGene(gene) {
    if (!gene) return;
    el('contig').value = gene.contig;
    selected = gene;
    const length = contigLength();
    el('from').max = el('to').max = length;
    const [from, to] = geneBounds(gene, length);
    el('from').value = from;
    el('to').value = to;
    draw();
  }

  function pointerBP(element, event) {
    const {left, right, canvas} = element.axis;
    const px = event.clientX - canvas.getBoundingClientRect().left - canvas.clientLeft;
    if (px < left || px > right) return null;
    return view.from + (px - left) / (right - left) * (view.to - view.from);
  }

  function nearestGene(element, bp) {
    let closest = null;
    let pixels = 8;
    const {x} = element.axis;
    for (const gene of visibleGenes) {
      const distance = Math.abs(x(middle(gene)) - x(bp));
      if (distance <= pixels) {
        closest = gene;
        pixels = distance;
      }
    }
    return closest;
  }

  function hover(element, event) {
    if (!view || !element.axis) return;
    const bp = pointerBP(element, event);
    for (const track of trackElements) {
      const cursor = track.querySelector('.track-cursor');
      cursor.hidden = bp === null;
      if (bp !== null) cursor.style.left = `${track.axis.x(bp) + track.axis.canvas.clientLeft}px`;
    }
    if (bp === null) return;
    const gene = nearestGene(element, bp);
    const coordinate = genomeBP(bp);
    const lines = [`${view.contig}  ${int(coordinate)} bp`];
    if (gene) {
      lines.push(`${gene.orf_id} ${gene.gene || ''}  ${int(genomeBP(gene.start))}–${int(genomeBP(gene.end))} bp`, gene.product || '',
          `ORF score ${number(gene.orf_score)} · Moving average ${number(gene.window_score)}${gene.donor_label ? ` · ${gene.donor_label}` : ''}`,
          gene.gene_gc == null ? '' : `Gene GC ${number(gene.gene_gc, 1)}%` +
            (gene.gc_delta == null ? '' : ` · ΔGC ${gene.gc_delta >= 0 ? '+' : ''}${number(gene.gc_delta, 1)} pt`) +
            (gene.gc3_delta == null ? '' : ` · ΔGC3 ${gene.gc3_delta >= 0 ? '+' : ''}${number(gene.gc3_delta, 1)} pt`) +
            (gene.cai == null ? '' : ` · CAI ${number(gene.cai)}`),
          gene.flags);
    }
    const window = contigDNA()?.windows[view.size];
    if (window) {
      const i = Math.round((coordinate - (view.size + 1) / 2) / window.step);
      const from = 1 + i * window.step, to = from + view.size - 1;
      if (i >= 0 && i < window.gc.length && coordinate >= from && coordinate <= to) {
        lines.push(`Window ${int(from)}–${int(to)} bp · GC ${number(window.gc[i], 2)}% · Composition deviation ${number(window.delta[i])}`);
      }
    }
    el('hover').textContent = lines.filter(Boolean).join('\n');
  }

  el('draw').onclick = draw;
  el('reset').onclick = extent;
  el('contig').onchange = extent;
  if (el('track-window')) el('track-window').onchange = draw;
  window.addEventListener('resize', draw);
  for (const element of trackElements) {
    const canvas = element.querySelector('canvas');
    canvas.addEventListener('pointermove', event => hover(element, event));
    canvas.addEventListener('pointerleave', () => {
      for (const track of trackElements) track.querySelector('.track-cursor').hidden = true;
    });
    if (element.dataset.genomeTrack === 'score') canvas.onclick = event => {
      const bp = pointerBP(element, event);
      if (bp !== null) zoomToGene(nearestGene(element, bp));
    };
  }
  // Table clicks zoom the genome view in place; the page stays on the table.
  document.addEventListener('click', event => {
    const action = event.target.closest('[data-zoom-orf]');
    if (action) zoomToGene(orfsById.get(action.dataset.zoomOrf));
  });
  extent();
}());
