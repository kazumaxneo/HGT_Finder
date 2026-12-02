(function () {
  'use strict';

  const normalize = value => String(value ?? '').normalize('NFKC').toLowerCase();
  const collator = new Intl.Collator('en', {numeric: true, sensitivity: 'base'});
  const MISSING = new Set(['', 'na', '—', '-']);
  const NUMBER = '[-+]?(?:\\d+\\.?\\d*|\\.\\d+)(?:e[-+]?\\d+)?';
  const COMPARISON = new RegExp(`^(>=|<=|>|<|=|≥|≤)?(${NUMBER})$`);
  const RANGE = new RegExp(`^(${NUMBER})(?:\\.\\.|~|–|-|to)(${NUMBER})$`);

  // Returns null for an empty filter, a predicate on numbers, or undefined when the text cannot be read.
  function numberCondition(text) {
    const value = normalize(text).replace(/\s+/g, '');
    if (!value) return null;
    const range = value.match(RANGE);
    if (range) {
      const [low, high] = [Number(range[1]), Number(range[2])].sort((a, b) => a - b);
      return x => x >= low && x <= high;
    }
    const match = value.match(COMPARISON);
    if (!match) return undefined;
    const limit = Number(match[2]);
    switch (match[1]) {
      case '>': return x => x > limit;
      case '<': return x => x < limit;
      case '>=': case '≥': return x => x >= limit;
      case '<=': case '≤': return x => x <= limit;
      case '=': return x => x === limit;
      default: {
        // A bare number matches the value as displayed to the precision typed.
        const [, fraction = '', exponent = '0'] = match[2].match(/^[^.e]*(?:\.(\d*))?(?:e([-+]?\d+))?$/);
        const tolerance = 0.5 * 10 ** (Number(exponent) - fraction.length) * (1 + 1e-9);
        return x => Math.abs(x - limit) <= tolerance;
      }
    }
  }

  function numericValue(row, column) {
    const sorted = row.sort_values?.[column];
    if (typeof sorted === 'number') return sorted;
    const cell = String(row.cells?.[column] ?? '').trim();
    return /^[-+]?(\d+\.?\d*|\.\d+)(e[-+]?\d+)?$/i.test(cell) ? Number(cell) : null;
  }

  function textCondition(text) {
    let value = normalize(text).trim();
    if (!value) return null;
    const negate = value.startsWith('!');
    if (negate) value = value.slice(1).trim();
    const exact = value.startsWith('=');
    if (exact) value = value.slice(1).trim();
    if (!value && !exact) return null;
    const test = exact ? (cell => (MISSING.has(cell.trim()) ? '' : cell.trim()) === value) : cell => cell.includes(value);
    return negate ? cell => !test(cell) : test;
  }

  // Compile one column filter into a row predicate. Empty filters return null; unreadable ones undefined.
  function compileFilter(column, type, value) {
    if (value == null || value === '') return null;
    if (type === 'select') {
      return value.startsWith('=') ? row => String(row.cells[column] ?? '') === value.slice(1)
        : row => row.classification === value;
    }
    if (type === 'tags') {
      const key = String(column);
      return value === '@none' ? row => !row.tags?.[key]?.length : row => Boolean(row.tags?.[key]?.includes(value));
    }
    if (type === 'number') {
      const condition = numberCondition(value);
      if (!condition) return condition;
      return row => {
        const x = numericValue(row, column);
        return x !== null && condition(x);
      };
    }
    const condition = textCondition(value);
    return condition && (row => condition(normalize(row.cells[column])));
  }

  function matchingRows(rows, query, filters = []) {
    const terms = normalize(query).trim().split(/\s+/).filter(Boolean);
    const classification = typeof filters === 'string' ? filters : '';
    const tests = classification ? [row => row.classification === classification]
      : typeof filters === 'string' ? [] : filters.filter(Boolean);
    if (!terms.length && !tests.length) return rows;
    return rows.filter(row => tests.every(test => test(row)) &&
                        terms.every(term => (row.key ?? normalize([row.id, ...row.cells].join(' '))).includes(term)));
  }

  function pageFor(rows, requested, pageSize) {
    const total = Math.ceil(rows.length / pageSize);
    const page = Math.max(1, Math.min(total, Math.floor(requested) || 1));
    const offset = (page - 1) * pageSize;
    return {page, total, offset, rows: rows.slice(offset, offset + pageSize)};
  }

  function sortedRows(rows, column, descending) {
    const value = row => row.sort_values?.[column] ?? row.cells[column];
    const missing = v => v == null || v === '' || v === 'NA' || v === '—';
    return [...rows].sort((a, b) => {
      const x = value(a), y = value(b);
      if (missing(x) || missing(y)) return Number(missing(x)) - Number(missing(y));
      const order = typeof x === 'number' && typeof y === 'number' ? x - y : collator.compare(x, y);
      return descending ? -order : order;
    });
  }

  if (typeof module !== 'undefined') {
    module.exports = {normalize, numberCondition, textCondition, compileFilter, matchingRows, pageFor, sortedRows};
  }
  if (typeof document === 'undefined') return;

  const root = document.currentScript.closest('[data-report-table]');
  const el = role => root.querySelector(`[data-role="${role}"]`);
  const {rows, page_size: defaultPageSize} = JSON.parse(el('data').textContent);
  const indexed = rows.map(row => ({...row, key: normalize([row.id, ...row.cells].join(' '))}));
  const body = root.querySelector('tbody');
  const tableId = root.querySelector('table').id;
  const columnCount = root.querySelector('thead tr').cells.length;
  const sortButtons = [...root.querySelectorAll('[data-sort-column]')];
  const filterControls = [...root.querySelectorAll('[data-filter-column]')];
  let matches = indexed;
  let currentPage = 1;
  let pageSize = defaultPageSize;
  let sortColumn = null;
  let descending = false;
  let selectedId = null;

  function render(requested) {
    const {page, total, offset, rows: visible} = pageFor(matches, requested, pageSize);
    currentPage = page;
    body.replaceChildren();
    for (const row of visible) {
      const tr = body.insertRow();
      tr.dataset.id = row.id;
      if (row.id === selectedId) tr.dataset.selected = '';
      if (row.classification) tr.dataset.classification = row.classification;
      row.cells.forEach((value, i) => {
        const td = tr.insertCell();
        if (row.zoom_columns?.includes(i)) {
          const button = document.createElement('button');
          button.type = 'button';
          button.className = 'gene-zoom';
          button.dataset.zoomOrf = row.id;
          button.textContent = value;
          button.title = `View ${row.id} and 1 kb on either side`;
          td.append(button);
        } else {
          td.textContent = value;
        }
        for (const [label, url] of row.links?.[i] ?? []) {
          if (td.childNodes.length) td.append(' · ');
          const a = document.createElement('a');
          a.textContent = label;
          a.setAttribute('href', url);
          td.append(a);
        }
      });
    }
    if (!visible.length) {
      const cell = body.insertRow().insertCell();
      cell.colSpan = columnCount;
      cell.className = 'empty-row';
      cell.textContent = 'No matching genes.';
    }
    el('prev').disabled = page <= 1;
    el('next').disabled = page >= total;
    el('page').disabled = total === 0;
    el('page').max = Math.max(1, total);
    el('page').value = total ? page : '';
    const format = n => n.toLocaleString('en-US');
    el('total').textContent = `/ ${format(total)}`;
    const range = visible.length ? `${format(offset + 1)}–${format(offset + visible.length)} of ${format(matches.length)}` : '0 matches';
    el('summary').textContent = matches.length === indexed.length ? range : `${range} (filtered from ${format(indexed.length)})`;
  }

  el('prev').onclick = () => render(currentPage - 1);
  el('next').onclick = () => render(currentPage + 1);
  el('page').onchange = event => render(event.target.valueAsNumber);
  const sizeControl = el('page-size');
  sizeControl.value = String(pageSize);
  sizeControl.onchange = event => {
    pageSize = Number(event.target.value);
    render(1);
  };
  const clear = el('clear-filters');
  function filter() {
    const tests = [];
    let active = Boolean(el('search').value.trim());
    for (const control of filterControls) {
      const test = compileFilter(Number(control.dataset.filterColumn), control.dataset.filterType, control.value);
      control.toggleAttribute('data-active', Boolean(test));
      if (test === undefined) control.setAttribute('aria-invalid', 'true');
      else control.removeAttribute('aria-invalid');
      if (test) tests.push(test);
      active ||= test !== null;
    }
    if (clear) clear.disabled = !active;
    matches = matchingRows(indexed, el('search').value, tests);
    if (sortColumn !== null) matches = sortedRows(matches, sortColumn, descending);
    // Share the filtered gene IDs, e.g. with the enrichment panel.
    const detail = {table: tableId, ids: matches.map(row => row.id)};
    (window.reportTableMatches ??= {})[tableId] = detail.ids;
    document.dispatchEvent(new CustomEvent('report-table-filter', {detail}));
    render(1);
  }
  el('search').oninput = filter;
  for (const control of filterControls) {
    control.addEventListener(control.tagName === 'SELECT' ? 'change' : 'input', filter);
  }
  if (clear) {
    clear.onclick = () => {
      el('search').value = '';
      for (const control of filterControls) control.value = '';
      filter();
    };
  }
  const sortSelect = el('sort-column');
  const orderSelect = el('sort-order');
  function setSort(column, isDescending) {
    sortColumn = column;
    descending = isDescending;
    for (const button of sortButtons) {
      const active = Number(button.dataset.sortColumn) === column;
      button.parentElement.toggleAttribute('aria-sort', active);
      if (active) button.parentElement.setAttribute('aria-sort', descending ? 'descending' : 'ascending');
      button.querySelector('span').textContent = active ? (descending ? '↓' : '↑') : '';
    }
    if (sortSelect) sortSelect.value = column === null ? '' : String(column);
    if (orderSelect && column !== null) orderSelect.value = descending ? 'desc' : 'asc';
    filter();
  }
  const sortKey = value => (value === '' ? null : /^\d+$/.test(value) ? Number(value) : value);
  if (sortSelect) sortSelect.onchange = () => setSort(sortKey(sortSelect.value), orderSelect?.value !== 'asc');
  if (orderSelect) orderSelect.onchange = () => sortColumn !== null && setSort(sortColumn, orderSelect.value !== 'asc');
  for (const button of sortButtons) {
    button.onclick = () => {
      const column = Number(button.dataset.sortColumn);
      setSort(column, sortColumn === column && !descending);
    };
  }
  // Mark the gene last opened in the genome view so the row is easy to find again.
  body.addEventListener('click', event => {
    const action = event.target.closest('[data-zoom-orf]');
    if (!action) return;
    selectedId = action.dataset.zoomOrf;
    for (const tr of body.rows) tr.toggleAttribute('data-selected', tr.dataset.id === selectedId);
  });
  filter();
}());
