const assert = require('node:assert/strict');
const {fitDistances, modelFor, svgFor, pointsTsv} = require('../gtdb_hgt/branch_distances.js');

const ranks = ['domain', 'phylum', 'class', 'order', 'family', 'genus', 'species'];
const entry = {orf_id: 'orf1', query: 'Q', focus: 'A', focus_source: 'top_intergenus_bitscore', points: [
    ['Q', 0, 0, 'Host'],
    ['A', .1, .02, 'Far'],
    ['B', .2, .2, 'Far'],
    ['C', .3, .3, 'Other'],
    ['D', .4, .4, 'Other'],
].map(([tip, host, gene, genus]) => ({tip, genome: tip, host, gene,
    taxonomy: ['d__Bacteria', 'p__P', 'c__C', 'o__O', 'f__F', 'g__' + genus, 's__' + tip]}))};

assert.deepEqual(fitDistances(entry, 'A'), {slope: 1, min: .2, max: .4, count: 3});
assert.equal(fitDistances({...entry, points: entry.points.slice(0, 4)}, 'A'), null);
const model = modelFor(entry, 'genus', ranks, 'A', 'residual', '*', .25, true);
const focus = model.points.find(row => row.isFocus);
assert.equal(focus.residual, -.08);
assert.equal(model.points.length, 3);
const rendered = svgFor(model);
assert.match(rendered.svg, /Observed − fitted distance/);
assert.match(rendered.svg, /Top hit from another genus \(circled\) · A · 20% of fitted distance/);
assert.match(rendered.svg, /r="9.5" fill="white" stroke="#a64431"/);
assert.match(pointsTsv(rendered.points), /expected\tresidual\tratio/);
const ungrouped = modelFor(entry, 'family', ranks, 'A', 'gene', '*', .25, true);
assert.equal(ungrouped.groups.size, 1);
assert.match(svgFor(ungrouped).svg, /stroke-dasharray="6 4"/);
assert.doesNotMatch(svgFor(modelFor(entry, 'genus', ranks, 'A', 'ratio', '*', 0, false)).svg, /NaN|Infinity/);
