(function () {
  'use strict';

  // Natural-log factorials for hypergeometric probabilities.
  function logFactorials(n) {
    const values = new Float64Array(n + 1);
    for (let i = 2; i <= n; i++) values[i] = values[i - 1] + Math.log(i);
    return values;
  }

  // One-sided Fisher exact test: P(X >= k) for k of n foreground genes in a term of size K among N genes.
  function upperTail(k, n, K, N, lf) {
    if (k <= 0) return 1;
    const choose = (a, b) => lf[a] - lf[b] - lf[a - b];
    const denominator = choose(N, n);
    let total = 0;
    for (let i = k, top = Math.min(n, K); i <= top; i++) {
      total += Math.exp(choose(K, i) + choose(N - K, n - i) - denominator);
    }
    return Math.min(1, total);
  }

  // Benjamini-Hochberg adjusted p-values, returned in input order.
  function adjust(pvalues) {
    const order = pvalues.map((p, i) => [p, i]).sort((a, b) => a[0] - b[0]);
    const q = new Array(pvalues.length);
    let running = 1;
    for (let r = order.length - 1; r >= 0; r--) {
      running = Math.min(running, order[r][0] * order.length / (r + 1));
      q[order[r][1]] = running;
    }
    return q;
  }

  // Over-representation of each term in `foreground` (gene indices) against the genes annotated in `database`.
  function enrich(database, foreground, {minSize = 3, maxSize = 500} = {}) {
    const annotated = new Map(database.genes);
    const universe = annotated.size;
    const fg = [...new Set(foreground)].filter(g => annotated.has(g));
    if (!fg.length) return {rows: [], n: 0, N: universe, tested: 0};
    const background = new Array(database.terms.length).fill(0);
    for (const terms of annotated.values()) for (const t of terms) background[t]++;
    const hits = new Map();
    for (const g of fg) {
      for (const t of annotated.get(g)) {
        if (!hits.has(t)) hits.set(t, []);
        hits.get(t).push(g);
      }
    }
    const lf = logFactorials(universe);
    const rows = [];
    for (const [t, K] of background.entries()) {
      if (K < minSize || K > maxSize) continue;
      const genes = hits.get(t) || [];
      const k = genes.length;
      rows.push({term: database.terms[t][0], name: database.terms[t][1], k, n: fg.length, K, N: universe,
                 fold: (k / fg.length) / (K / universe), p: upperTail(k, fg.length, K, universe, lf), genes});
    }
    const q = adjust(rows.map(r => r.p));
    rows.forEach((r, i) => { r.q = q[i]; });
    rows.sort((a, b) => a.p - b.p || b.fold - a.fold || a.term.localeCompare(b.term));
    return {rows, n: fg.length, N: universe, tested: rows.length};
  }

  if (typeof module !== 'undefined') module.exports = {logFactorials, upperTail, adjust, enrich};
  if (typeof document === 'undefined') return;

  const root = document.currentScript.closest('[data-enrichment]');
  const el = role => root.querySelector(`[data-role="${role}"]`);
  const data = JSON.parse(el('data').textContent);
  const idIndex = new Map(data.orf_ids.map((id, i) => [id, i]));
  let filtered = null;
  const setSelect = el('set');
  const filterOption = new Option('Genes matching the current table filters', 'table');
  setSelect.add(filterOption);
  function useTableIds(ids) {
    filtered = ids.map(id => idIndex.get(id)).filter(i => i !== undefined);
    filterOption.textContent = `Genes matching the current table filters (${filtered.length.toLocaleString('en-US')})`;
  }
  if (window.reportTableMatches?.genes) useTableIds(window.reportTableMatches.genes);
  document.addEventListener('report-table-filter', event => {
    if (event.detail?.table !== 'genes') return;
    useTableIds(event.detail.ids);
    if (setSelect.value === 'table') run();
  });

  const format = (x, digits = 2) => (x < 1e-3 ? x.toExponential(digits) : x.toFixed(digits + 1));
  const link = (database, term) => {
    if (database.startsWith('GO')) return `https://amigo.geneontology.org/amigo/term/${term}`;
    if (database === 'KEGG pathway') return `https://www.kegg.jp/pathway/${term}`;
    if (database === 'KEGG module') return `https://www.kegg.jp/module/${term}`;
    if (database === 'KEGG orthology') return `https://www.kegg.jp/entry/${term}`;
    if (database === 'Pfam') return `https://www.ebi.ac.uk/interpro/search/text/${encodeURIComponent(term)}/`;
    return null;
  };
  let lastResult = null;

  function foreground() {
    if (setSelect.value === 'table') return filtered ?? [];
    return data.sets.find(s => s.key === setSelect.value)?.genes ?? [];
  }

  function run() {
    const database = data.databases.find(d => d.name === el('database').value);
    const body = root.querySelector('tbody');
    body.replaceChildren();
    if (!database) return;
    const minSize = Math.max(Number(el('min').min), Number(el('min').value) || 0);
    const maxSize = Math.max(minSize, Number(el('max').value) || Infinity);
    const cutoff = Number(el('fdr').value);
    const result = enrich(database, foreground(), {minSize, maxSize});
    lastResult = {database: database.name, set: setSelect.selectedOptions[0].textContent, ...result};
    const shown = result.rows.filter(r => r.q <= cutoff).slice(0, 300);
    const significant = result.rows.filter(r => r.q <= cutoff).length;
    el('summary').textContent = `${result.n.toLocaleString('en-US')} of ${result.N.toLocaleString('en-US')} genes with ` +
      `${database.name} annotation in the gene set · ${result.tested.toLocaleString('en-US')} terms tested · ` +
      `${significant.toLocaleString('en-US')} with FDR ≤ ${cutoff}`;
    for (const r of shown) {
      const tr = body.insertRow();
      const termCell = tr.insertCell();
      const url = link(database.name, r.term);
      if (url) {
        const a = document.createElement('a');
        a.href = url;
        a.target = '_blank';
        a.rel = 'noopener';
        a.textContent = r.term;
        termCell.append(a);
      } else {
        termCell.textContent = r.term;
      }
      tr.insertCell().textContent = r.name || '—';
      tr.insertCell().textContent = `${r.k} / ${r.n}`;
      tr.insertCell().textContent = `${r.K} / ${r.N}`;
      tr.insertCell().textContent = r.fold.toFixed(2);
      tr.insertCell().textContent = format(r.p);
      tr.insertCell().textContent = format(r.q);
      const genes = tr.insertCell();
      genes.className = 'enrichment-genes';
      genes.textContent = r.genes.map(g => data.labels[g]).join(', ');
    }
    if (!shown.length) {
      const cell = body.insertRow().insertCell();
      cell.colSpan = 8;
      cell.className = 'empty-row';
      cell.textContent = result.n ? `No terms with FDR ≤ ${cutoff}.` : 'No annotated genes in this gene set.';
    }
  }

  el('download').onclick = () => {
    if (!lastResult) return;
    const lines = [['gene_set', 'database', 'term', 'name', 'genes_in_set_with_term', 'genes_in_set',
                    'genes_with_term', 'annotated_genes', 'fold_enrichment', 'p_value', 'fdr', 'genes'].join('\t')];
    for (const r of lastResult.rows) {
      lines.push([lastResult.set, lastResult.database, r.term, r.name, r.k, r.n, r.K, r.N, r.fold.toFixed(4),
                  r.p.toExponential(4), r.q.toExponential(4), r.genes.map(g => data.orf_ids[g]).join(',')].join('\t'));
    }
    const blob = new Blob([lines.join('\n') + '\n'], {type: 'text/tab-separated-values'});
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `enrichment_${lastResult.database.replace(/\W+/g, '_')}.tsv`;
    a.click();
    URL.revokeObjectURL(a.href);
  };
  for (const role of ['set', 'database', 'min', 'max', 'fdr']) el(role).addEventListener('change', run);
  run();
}());
