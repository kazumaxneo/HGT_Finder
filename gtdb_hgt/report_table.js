(function () {
  'use strict';

  const normalize = value => String(value ?? '').normalize('NFKC').toLowerCase();
  const collator = new Intl.Collator('en', {numeric: true, sensitivity: 'base'});

  function matchingRows(rows, query, classification = '') {
    const terms = normalize(query).trim().split(/\s+/).filter(Boolean);
    if (!terms.length && !classification) return rows;
    return rows.filter(row => (!classification || row.classification === classification) &&
                        terms.every(term => row.key.includes(term)));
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

  if (typeof module !== 'undefined') module.exports = {normalize, matchingRows, pageFor, sortedRows};
  if (typeof document === 'undefined') return;

  const root = document.currentScript.closest('[data-report-table]');
  const el = role => root.querySelector(`[data-role="${role}"]`);
  const {rows, page_size: defaultPageSize} = JSON.parse(el('data').textContent);
  const indexed = rows.map(row => ({...row, key: normalize([row.id, ...row.cells].join(' '))}));
  const body = root.querySelector('tbody');
  const sortButtons = [...root.querySelectorAll('[data-sort-column]')];
  let matches = indexed;
  let currentPage = 1;
  let pageSize = defaultPageSize;
  let sortColumn = null;
  let descending = false;

  function render(requested) {
    const {page, total, offset, rows: visible} = pageFor(matches, requested, pageSize);
    currentPage = page;
    body.replaceChildren();
    for (const row of visible) {
      const tr = body.insertRow();
      tr.dataset.id = row.id;
      if (row.classification) tr.dataset.classification = row.classification;
      row.cells.forEach((value, i) => {
        const td = tr.insertCell();
        if (row.zoom === i) {
          const button = document.createElement('button');
          button.type = 'button';
          button.className = 'gene-zoom';
          button.dataset.zoomOrf = row.id;
          button.textContent = value || 'View locus';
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
      cell.colSpan = root.querySelectorAll('th').length;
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
    el('summary').textContent = visible.length ? `${format(offset + 1)}–${format(offset + visible.length)} of ${format(matches.length)}` : '0 matches';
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
  const classification = el('classification');
  function filter() {
    matches = matchingRows(indexed, el('search').value, classification?.value);
    if (sortColumn !== null) matches = sortedRows(matches, sortColumn, descending);
    render(1);
  }
  el('search').oninput = filter;
  if (classification) classification.onchange = filter;
  for (const button of sortButtons) {
    button.onclick = () => {
      const column = Number(button.dataset.sortColumn);
      descending = sortColumn === column && !descending;
      sortColumn = column;
      for (const other of sortButtons) {
        other.parentElement.removeAttribute('aria-sort');
        other.querySelector('span').textContent = '';
      }
      button.parentElement.setAttribute('aria-sort', descending ? 'descending' : 'ascending');
      button.querySelector('span').textContent = descending ? '↓' : '↑';
      filter();
    };
  }
  render(1);
}());
