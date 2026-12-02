const assert = require('node:assert/strict');
const {logFactorials, upperTail, adjust, enrich} = require('../gtdb_hgt/report_enrichment.js');

const lf = logFactorials(20);
const close = (a, b, eps = 1e-12) => assert.ok(Math.abs(a - b) < eps, `${a} != ${b}`);
close(upperTail(5, 5, 5, 10, lf), 1 / 252);
close(upperTail(0, 5, 5, 10, lf), 1);
// P(X >= 2) with N=10, K=3, n=4: [C(3,2)C(7,2) + C(3,3)C(7,1)] / C(10,4) = (63 + 7) / 210
close(upperTail(2, 4, 3, 10, lf), 70 / 210);
assert.deepEqual(adjust([0.01, 0.04, 0.03]).map(q => +q.toFixed(6)), [0.03, 0.04, 0.04]);

// Ten annotated genes; term 0 is held by genes 0-3, term 1 by genes 4-9, term 2 by genes 0 and 5.
const database = {name: 'COG category', terms: [['V', 'Defense'], ['S', 'Unknown'], ['L', 'Repair']],
  genes: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9].map(g => [g, [g < 4 ? 0 : 1, ...(g === 0 || g === 5 ? [2] : [])]])};
const result = enrich(database, [0, 1, 2, 3, 42], {minSize: 2});
assert.equal(result.n, 4);   // gene 42 has no annotation and leaves the test
assert.equal(result.N, 10);
assert.equal(result.rows[0].term, 'V');
assert.deepEqual(result.rows[0].genes, [0, 1, 2, 3]);
close(result.rows[0].p, 1 / 210);
close(result.rows[0].fold, 2.5);
assert.deepEqual(result.rows.map(r => r.term), ['V', 'L', 'S']);
assert.equal(result.rows[2].k, 0);
assert.equal(result.rows[2].p, 1);
assert.equal(result.tested, 3);
close(result.rows[0].q, 3 / 210);
assert.equal(enrich(database, [0, 1, 2, 3], {minSize: 5}).tested, 1);
assert.deepEqual(enrich(database, [42], {minSize: 2}), {rows: [], n: 0, N: 10, tested: 0});
