const assert = require('node:assert/strict');
const {normalize, matchingRows, pageFor, sortedRows} = require('../gtdb_hgt/report_table.js');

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

const scores = [
  {cells: ['gene10', '0.234'], sort_values: {1: .2344}},
  {cells: ['gene2', '0.234'], sort_values: {1: .2338}},
  {cells: ['gene1', '-0.123'], sort_values: {1: -.123}},
  {cells: ['—', 'NA']},
];
assert.deepEqual(sortedRows(scores, 0, false), [scores[2], scores[1], scores[0], scores[3]]);
assert.deepEqual(sortedRows(scores, 1, false), [scores[2], scores[1], scores[0], scores[3]]);
assert.deepEqual(sortedRows(scores, 1, true), scores);
