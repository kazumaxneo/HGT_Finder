const assert = require('node:assert/strict');
const {geneBounds, windowsInView} = require('../gtdb_hgt/report_genome.js');

assert.deepEqual(geneBounds({start: 308762, end: 309826}, 8234322), [307762, 310826]);
assert.deepEqual(geneBounds({start: 167, end: 1546}, 8234322), [1, 2546]);
assert.deepEqual(geneBounds({start: 8100, end: 8200}, 8300), [7100, 8300]);
assert.deepEqual(geneBounds({origin_parts: [[1, 2], [8233083, 8234322]]}, 8234322), [8232083, 1002]);
assert.deepEqual(geneBounds({origin_parts: [[1, 50], [900, 1000]]}, 1000), [1, 1000]);
assert.deepEqual(windowsInView([41, null, 50, 38], 1000, 250, 700, 1050), [[750.5, null], [1000.5, 50]]);
assert.deepEqual(windowsInView([40], 1000, 250, 1, 250), []);
