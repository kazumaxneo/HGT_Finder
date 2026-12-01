const phylogenyView = (() => {
  'use strict';
  const rankNames = {domain: 'Domain', phylum: 'Phylum', class: 'Class', order: 'Order', family: 'Family', genus: 'Genus', species: 'Species'};
  const escape = text => String(text).replace(/[&<>"']/g, ch => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[ch]));
  const speciesName = point => point.taxonomy[6]?.replace(/^s__/, '') || point.genome;

  function taxonKey(point, index) {
    return point.taxonomy[index] ? point.taxonomy.slice(0, index + 1).join(';') : '';
  }

  function color(key, host) {
    if (!key) return '#85959b';
    if (key === host) return '#226e8e';
    let hash = 2166136261;
    for (const ch of key) hash = Math.imul(hash ^ ch.codePointAt(0), 16777619) >>> 0;
    return `hsl(${hash % 360}, ${55 + (hash >>> 8) % 22}%, ${35 + (hash >>> 16) % 17}%)`;
  }

  function treeNote(layout) {
    const units = layout.scale ? 'Branch lengths are in substitutions per site.' : 'Zero-length branches are spaced by topology.';
    const threeTips = layout.tips === 3 ? ' This three-tip tree shows branch lengths. Comparing unrooted splits requires at least four tips.' : '';
    return `Branches with a single taxon use its color. Mixed clades are gray. ${units}${threeTips}`;
  }

  function treeSvg(entry, rankIndex, focus) {
    const {nodes, height, scale, unplotted_tips: extra} = entry.tree_layout;
    const points = new Map(entry.points.map(point => [point.tip, point]));
    const unplotted = new Map(Object.entries(extra));
    const host = taxonKey(points.get(entry.query), rankIndex);
    const taxa = [];
    const labels = [];
    for (let i = nodes.length - 1; i >= 0; i--) {
      const node = nodes[i];
      if (node.children) {
        const first = taxa[node.children[0]];
        taxa[i] = first && node.children.every(child => taxa[child] === first) ? first : null;
      } else {
        const point = points.get(node.tip) || unplotted.get(node.tip) || {genome: node.tip, taxonomy: []};
        taxa[i] = taxonKey(point, rankIndex);
        const species = speciesName(point);
        labels[i] = species === node.tip ? node.tip : `${species} [${node.tip}]`;
      }
    }
    const stroke = i => taxa[i] === null ? '#627783' : color(taxa[i], host);
    const width = Math.max(1020, 800 + 8 * labels.reduce((max, label) => Math.max(max, label.length), 0));
    let svg = `<svg xmlns="http://www.w3.org/2000/svg" class="gene-phylogeny" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img" aria-label="Gene phylogeny with branch lengths">
<style>.gene-phylogeny text{font:14px system-ui;fill:#273d47;dominant-baseline:middle}.gene-phylogeny .query,.gene-phylogeny .reference{font-weight:700}</style>`;
    for (const [i, node] of nodes.entries()) {
      if (node.children) {
        const top = nodes[node.children[0]].y, bottom = nodes[node.children.at(-1)].y;
        svg += `<path d="M${node.x},${top}V${bottom}" stroke="${stroke(i)}" fill="none"/>`;
        for (const child of node.children) {
          const branch = nodes[child];
          const tip = branch.tip ? ` data-tree-tip="${escape(branch.tip)}"` : '';
          svg += `<path d="M${node.x},${branch.y}H${branch.x}" stroke="${stroke(child)}" stroke-width="1.6" fill="none"${tip}/>`;
        }
        continue;
      }
      const role = node.tip === entry.query ? 'query' : node.tip === focus ? 'reference' : '';
      const suffix = role === 'query' ? ' · Query' : role === 'reference' ? ' · Highlighted reference' : '';
      if (role) {
        const border = role === 'query' ? '#344f60' : '#a64431';
        svg += `<circle cx="${node.x}" cy="${node.y}" r="3.5" fill="white" stroke="${border}" stroke-width="1.6"/>`;
      }
      svg += `<text x="${node.x + 8}" y="${node.y}" class="${role}">${escape(labels[i] + suffix)}</text>`;
    }
    if (scale) {
      svg += `<path d="M25,${height - 14}H${scale.x}" stroke="#273d47"/>
<text x="${scale.x + 8}" y="${height - 14}">${escape(scale.label)}</text>`;
    }
    return svg + '</svg>';
  }

  return {rankNames, escape, speciesName, taxonKey, color, treeNote, treeSvg};
})();

if (typeof module !== 'undefined') module.exports = phylogenyView;
