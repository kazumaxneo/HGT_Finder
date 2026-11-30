const assert = require('node:assert/strict');
const {normalize, matchingRows, pageFor} = require('../gtdb_hgt/report_table.js');

const rows = Array.from({length: 45}, (_, i) => ({
  id: i + 1,
  key: normalize(`ORF_${i + 1} ${i === 31 ? 'nifK' : 'gyrB'}`),
  classification: i === 31 ? 'hgt_candidate' : 'vertical_compatible',
}));
assert.deepEqual(pageFor(rows, 1, 20).rows, rows.slice(0, 20));
assert.deepEqual(pageFor(rows, 2, 20).rows, rows.slice(20, 40));
assert.deepEqual(pageFor(rows, 50, 20), {page: 3, total: 3, offset: 40, rows: rows.slice(40)});
assert.deepEqual(matchingRows(rows, ' ＮＩＦＫ  orf_32 '), [rows[31]]);
assert.deepEqual(matchingRows(rows, 'gyrB ORF_32'), []);
assert.deepEqual(matchingRows(rows, 'nifK', 'hgt_candidate'), [rows[31]]);
assert.deepEqual(matchingRows(rows, 'nifK', 'vertical_compatible'), []);
assert.deepEqual(matchingRows(rows, ' ', 'hgt_candidate'), [rows[31]]);
assert.deepEqual(pageFor([], 2, 20), {page: 1, total: 0, offset: 0, rows: []});
