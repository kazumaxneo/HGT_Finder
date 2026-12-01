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
const extra = [{cells: ['a'], sort_values: {nb: 0.2}}, {cells: ['b'], sort_values: {nb: 0.9}}, {cells: ['c']}];
assert.deepEqual(sortedRows(extra, 'nb', true), [extra[1], extra[0], extra[2]]);
assert.deepEqual(sortedRows(extra, 'nb', false), [extra[0], extra[1], extra[2]]);

// Column filters
const {numberCondition, textCondition, compileFilter} = require('../gtdb_hgt/report_table.js');
const ok = (text, values) => values.map(numberCondition(text));
assert.equal(numberCondition('  '), null);
assert.equal(numberCondition('abc'), undefined);
assert.equal(numberCondition('>='), undefined);
assert.deepEqual(ok('>=0.15', [0.149, 0.15, 0.2]), [false, true, true]);
assert.deepEqual(ok('≥ 0.15', [0.149, 0.15]), [false, true]);
assert.deepEqual(ok('＜０', [-0.1, 0, 0.1]), [true, false, false]);
assert.deepEqual(ok('<=80', [80, 80.1]), [true, false]);
assert.deepEqual(ok('0.1-0.3', [0.09, 0.1, 0.3, 0.31]), [false, true, true, false]);
assert.deepEqual(ok('0.3..0.1', [0.2]), [true]);
assert.deepEqual(ok('-0.2--0.1', [-0.25, -0.15, -0.05]), [false, true, false]);
assert.deepEqual(ok('-0.05', [-0.05, -0.0504, -0.056]), [true, true, false]);
assert.deepEqual(ok('0.234', [0.2344, 0.2338, 0.2346]), [true, true, false]);
assert.deepEqual(ok('5', [5, 4.6, 5.4, 6]), [true, true, true, false]);
assert.deepEqual(ok('=5', [5, 5.1]), [true, false]);
assert.deepEqual(ok('1e-5', [0.00001, 0.000014, 0.4]), [true, true, false]);
assert.deepEqual(ok('.5', [0.5, 0.56]), [true, false]);

assert.equal(textCondition(' '), null);
assert.equal(textCondition('!'), null);
assert.equal(textCondition('nos')('g__nostoc'), true);
assert.equal(textCondition('=g__Nostoc')('g__nostoc_b'), false);
assert.equal(textCondition('=g__Nostoc')('g__nostoc'), true);
assert.equal(textCondition('!hypothetical')('hypothetical protein'), false);
assert.equal(textCondition('=')('—'), true);
assert.equal(textCondition('=')('nifk'), false);
assert.equal(textCondition('!=')('nifk'), true);

const genes = [
  {id: 'a', classification: 'hgt_candidate', cells: ['HGT', 'a', 'nifK', '0.410', 'g__Calothrix', ''], sort_values: {3: 0.41}},
  {id: 'b', classification: 'hgt_candidate', cells: ['HGT (limited support)', 'b', '', '0.020', 'g__Nostoc_B', 'x; y 0.5'],
   sort_values: {3: 0.02}, tags: {5: ['x', 'y']}},
  {id: 'c', classification: 'vertical_compatible', cells: ['Orthologous (narrow margin)', 'c', 'gyrB', 'NA', 'g__Nostoc', 'y'],
   tags: {5: ['y']}},
  {id: 'd', classification: 'unresolved', cells: ['Unknown', 'd', '—', '-0.200', '', ''], sort_values: {3: -0.2}},
];
const ids = (...filters) => matchingRows(genes, '', filters.map(f => compileFilter(...f))).map(row => row.id);
assert.deepEqual(ids([0, 'select', 'hgt_candidate']), ['a', 'b']);
assert.deepEqual(ids([0, 'select', '=HGT (limited support)']), ['b']);
assert.deepEqual(ids([0, 'select', '=Orthologous (narrow margin)']), ['c']);
assert.deepEqual(ids([0, 'select', '']), ['a', 'b', 'c', 'd']);
assert.deepEqual(ids([3, 'number', '>=0.15']), ['a']);
assert.deepEqual(ids([3, 'number', '<0.15']), ['b', 'd']);
assert.equal(compileFilter(3, 'number', '>>1'), undefined);
assert.deepEqual(ids([5, 'tags', 'y']), ['b', 'c']);
assert.deepEqual(ids([5, 'tags', '@none']), ['a', 'd']);
assert.deepEqual(ids([4, 'text', 'nostoc']), ['b', 'c']);
assert.deepEqual(ids([4, 'text', '=g__Nostoc']), ['c']);
assert.deepEqual(ids([2, 'text', '=']), ['b', 'd']);
assert.deepEqual(ids([0, 'select', 'hgt_candidate'], [4, 'text', 'nostoc']), ['b']);
assert.deepEqual(ids([0, 'select', 'hgt_candidate'], [3, 'number', '>=0.15'], [5, 'tags', 'y']), []);
assert.deepEqual(matchingRows(genes, 'gyrB', [compileFilter(0, 'select', 'vertical_compatible')]).map(row => row.id), ['c']);
