const assert = require('node:assert/strict');
const {fitDistances, modelFor, svgFor, pointsTsv} = require('../gtdb_hgt/branch_distances.js');
const {treeSvg} = require('../gtdb_hgt/phylogeny_view.js');

const ranks = ['domain', 'phylum', 'class', 'order', 'family', 'genus', 'species'];
const entry = {orf_id: 'orf1', query: 'Q', focus: 'A', focus_source: 'nearest_gene_distance', points: [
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
assert.match(rendered.svg, /Closest in gene tree \(circled\) · A · 20% of fitted distance/);
assert.match(rendered.svg, /r="9.5" fill="white" stroke="#a64431"/);
assert.match(pointsTsv(rendered.points), /expected\tresidual\tratio/);
const ungrouped = modelFor(entry, 'family', ranks, 'A', 'gene', '*', .25, true);
assert.equal(ungrouped.groups.size, 1);
assert.match(svgFor(ungrouped).svg, /stroke-dasharray="6 4"/);
assert.doesNotMatch(svgFor(modelFor(entry, 'genus', ranks, 'A', 'ratio', '*', 0, false)).svg, /NaN|Infinity/);

const manyTaxa = {...entry, points: [entry.points[0], ...Array.from({length: 13}, (_, i) => ({
    ...entry.points[1], tip: `R${i}`, host: .01 * (i + 1), bitscore: i === 12 ? 200 : 150,
    taxonomy: [...entry.points[1].taxonomy.slice(0, 5), `g__Taxon ${String(i).padStart(2, '0')}`, `s__R${i}`],
}))]};
const crowded = svgFor(modelFor(manyTaxa, 'genus', ranks, 'R11', 'gene', '*', 0, true));
assert.match(crowded.svg, /font-weight="650">Taxon 12<title>/);
assert.match(crowded.svg, /font-size="12">Taxon 11<title>/);
assert.match(crowded.svg, /Top bit score 200/);
assert.equal(crowded.svg.match(/>Taxon \d+<title>/g).length, 12);
const zoomed = svgFor(modelFor(manyTaxa, 'genus', ranks, 'R11', 'gene', '*', .12, true));
assert.doesNotMatch(zoomed.svg, /Taxon 12/);

const identities = {A: 96.5, B: 90, C: 85, D: 80};
const withIdentity = {...entry, points: entry.points.map(p => ({...p, pident: identities[p.tip]}))};
const blastp = modelFor(withIdentity, 'genus', ranks, 'A', 'blastp', '*', 0, true);
assert.equal(blastp.points.find(p => p.isFocus).shown, .035);
assert.equal(blastp.points.find(p => p.isQuery).blastp_distance, 0);
assert.equal(blastp.fit.slope, .5);
assert.match(svgFor(blastp).svg, /BLASTP p-distance \(1 − identity\)/);
assert.match(pointsTsv(blastp.points, 'blastp'), /96\.5\t0\.035\tblastp\t0\.035/);
const partial = modelFor({...withIdentity, points: withIdentity.points.map(p => p.tip === 'B' ? {...p, pident: null} : p)},
  'genus', ranks, 'A', 'blastp', '*', 0, true);
assert.equal(partial.fit, null);
assert.ok(!partial.points.some(p => p.tip === 'B'));

const queryOnly = modelFor({...entry, query_only: true, focus: null, points: [{...entry.points[0], gene: null}]},
  'genus', ranks, '', 'blastp', '*', 0, true);
const selfPlot = svgFor(queryOnly);
assert.equal(queryOnly.fit, null);
assert.equal(selfPlot.points.length, 1);
assert.equal(selfPlot.points[0].host, 0);
assert.equal(selfPlot.points[0].shown, 0);
assert.equal(selfPlot.points[0].pident, 100);
assert.match(selfPlot.svg, /Query only · No eligible reference hits/);
assert.doesNotMatch(selfPlot.svg, /NaN|Infinity|stroke-dasharray/);

const tree = {...entry, tree_layout: {height: 150, scale: null, unplotted_tips: {}, nodes: [
  {x: 25, y: 46, children: [1, 2]},
  {x: 100, y: 24, tip: 'Q'},
  {x: 50, y: 68, children: [3, 4]},
  {x: 100, y: 56, tip: 'A'},
  {x: 110, y: 80, tip: 'B'},
]}};
const genusSvg = treeSvg(tree, ranks.indexOf('genus'), 'A');
const familySvg = treeSvg(tree, ranks.indexOf('family'), 'B');
const colorFor = (svg, tip) => svg.match(new RegExp(`stroke="([^"]+)"[^>]+data-tree-tip="${tip}"`))[1];
assert.equal(colorFor(genusSvg, 'A'), model.groups.get(focus.key).color);
assert.equal(colorFor(familySvg, 'A'), ungrouped.groups.values().next().value.color);
assert.notEqual(colorFor(genusSvg, 'A'), colorFor(familySvg, 'A'));
assert.ok(genusSvg.includes('stroke="#627783"'));
assert.match(familySvg, /class="reference">B · Highlighted reference/);

const {callTitle} = require('../gtdb_hgt/branch_distances.js');
assert.deepEqual(callTitle('HGT'), {kind: 'hgt', title: 'HGT candidate', detail: ''});
assert.deepEqual(callTitle('HGT (limited support)'), {kind: 'hgt', title: 'HGT candidate', detail: 'limited support'});
assert.deepEqual(callTitle('Orthologous (low coverage, narrow margin)'),
                 {kind: 'ortholog', title: 'Ortholog candidate', detail: 'low coverage, narrow margin'});
assert.deepEqual(callTitle(''), {kind: 'unknown', title: 'Unknown (unresolved)', detail: ''});
