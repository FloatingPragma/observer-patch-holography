// Check signed releases on the native Collider, then check the predicted pair counts.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pinned, sha } from "../pinned.mjs";

const { OPP, digestOfRun, pageOf, run, screen } = await pinned(process.argv[2]);

function settle(level, seed, prepare, base) {
  const { files } = run({ level, seeds: [seed], prepare, named: "all", full: true, receipts: true });
  if (!prepare) assert.equal(digestOfRun(level, seed, files), base);
  return files.get(`pages-${seed}.bin`);
}

function fresh(level, seed, ends) {
  const pages = new Uint8Array(2*ends.length);
  for (const b of [0, 1]) {
    // Each journal starts at the same endpoint. For slot 1, use a straight
    // comparison in slot 0 to preserve that input. Its page is discarded.
    const prepare = ends.map(opening => b === 0 ? { opening } :
      { opening, requests: [opening, null, null] });
    const output = settle(level, seed, Object.fromEntries(prepare.entries()));
    for (const [h, p] of ends.entries()) {
      if (b) {
        const [, q, , w] = pageOf(output[3*h]);
        assert(q === p && w === 1);
      }
      pages[2*h+b] = output[3*h+b];
    }
  }
  return pages;
}

function contacts({ n, across, back }, pages) {
  return Array.from({ length: 2*n }, (_, i) => [0, 1, 2].map(k => {
    const index = 3*Math.floor(i/2)+k;
    const j = across[index];
    const other = 3*j+back[index];
    const swap = pages !== undefined && pageOf(pages[index])[3] !== pageOf(pages[other])[3];
    return 2*j + ((i % 2) ^ Number(swap));
  }));
}

// Follow the local cyclic contact order. A negative product on a face
// sends a journal to its opposite label after one circuit.
function oddFaces({ n, across, back }, pages) {
  const seen = new Set();
  let total = 0, odd = 0;
  for (let start=0; start<3*n; start++) {
    if (seen.has(start)) continue;
    let sign = 1, i = start;
    do {
      assert(!seen.has(i));
      seen.add(i);
      const h = across[i], k = back[i];
      sign *= pageOf(pages[i])[3] * pageOf(pages[3*h+k])[3];
      i = 3*h + (k+1)%3;
    } while (i !== start);
    total++;
    if (sign < 0) odd++;
  }
  assert.equal(n - 3*n/2 + total, 2);
  assert.equal(odd%2, 0);
  return odd;
}

function distances(graph, start) {
  const d = Array(graph.length).fill(Infinity);
  d[start] = 0;
  const queue = [start];
  for (const i of queue) {
    for (const j of graph[i]) {
      assert(graph[j].includes(i));
      if (d[j] !== Infinity) continue;
      d[j] = d[i]+1;
      queue.push(j);
    }
  }
  return d;
}

// A comparison is kept at both ends of the answering contact. A seal
// originates at just one journal and still sets the growth horizon.
function comparisonTimes(graph, rows) {
  return rows.map(d => d.map((t, i) => Math.min(t, d[graph[i][i%2]])));
}

// At a given writer only the second arrival matters. A simultaneous third
// arrival spoils exclusivity, and a later entry cannot erase a source.
function counts(rows, arrivals, sources, readers) {
  const pooled = new Set(), shared = new Set();
  const ends = readers.map(h => Math.max(...rows[h]));
  for (const [writer, d] of arrivals.entries()) {
    const [a, b, c] = [...sources].sort((x, y) => d[x]-d[y]);
    if (d[b] >= d[c]) continue;
    const pair = Math.min(a, b)*rows.length + Math.max(a, b);
    pooled.add(pair);
    if (readers.every((h, j) => d[b]+rows[writer][h] <= ends[j])) shared.add(pair);
  }
  return [pooled.size, shared.size];
}

// Retain all distinct cumulative masks on the twenty registered addresses.
function census(rows) {
  const masks = new Set(), step = rows.length/20;
  for (const d of rows) {
    const batches = Array(rows.length).fill(0);
    for (let h=0; h<20; h++) {
      const t = d[h*step];
      if (Number.isFinite(t)) batches[t] |= 1 << h;
    }
    let mask = 0;
    for (const next of batches) {
      mask |= next;
      if (next) masks.add(mask);
    }
  }
  const last = new Uint32Array(1 << 20), result = {};
  function visit(first, left, group) {
    if (left) {
      for (let i=first; i<=20-left; i++) visit(i+1, left-1, group | (1 << i));
      return;
    }
    let pairs = 0;
    for (const mask of masks) {
      const bits = mask & group;
      const rest = bits & (bits-1);
      if (rest && !(rest & (rest-1)) && last[bits] !== group) {
        last[bits] = group;
        pairs++;
      }
    }
    result[pairs] = (result[pairs] ?? 0)+1;
  }
  visit(0, 5, 0);
  assert.equal(Object.values(result).reduce((a,b) => a+b), 15504);
  return result;
}

const original = [
  [[75,61,89,22,21,133,99,51], [99,130]],
  [[138,111,21,117,10,42,35,145,132,46], [136,140]],
  [[144,48,33,108,55,102,118,142,45,38,69], [109,111]],
];
const retained = new Map([
  [20261224, [[94,76,16,109,128,156,25,101], [83,89], [28,25]]],
  [881, [[136,19,154,15,97,77,29,125,62,41,22], [56,143], [40,38]]],
]);
const expected = new Set(["1/881/2000000", "1/20261224/1000000", "1/20261224/2000000"]);
const issuedHashes = new Map();
const controls = new Map();
for (const level of [0, 1]) {
  for (const seed of [321, 881, 43941000, 43941001, 43941002, 43941003]) {
    expected.add(`${level}/${seed}/1000000`);
  }
}
const { runs } = JSON.parse(readFileSync(new URL("results.json", import.meta.url), "utf8"));
for (const row of runs) {
  const { level, seed, offset, openings, pages } = row;
  assert([level, seed, offset].every(Number.isSafeInteger));
  assert(expected.delete(`${level}/${seed}/${offset}`));
  const chart = screen(false, level);
  const initial = settle(level, seed, undefined, row.base);
  assert.equal(sha().update(initial).digest("hex"), openings);
  const ends = Array.from({ length: chart.n }, (_, h) => {
    const [, q, , w] = pageOf(initial[3*h+2]);
    return w === 1 ? q : OPP[q];
  });
  const issued = fresh(level, seed+offset, ends);
  assert.equal(sha().update(issued).digest("hex"), pages);

  if (!controls.has(level)) {
    const straight = contacts(chart);
    const rows = straight.map((_, i) => distances(straight, i));
    const a = census(rows), b = census(comparisonTimes(straight, rows));
    assert(!a[10] && !b[10]);
    controls.set(level, [a, b]);
  }
  assert.deepEqual(controls.get(level), [row.straight, row.straightContacts]);
  assert.equal(oddFaces(chart, initial), row.oddFaces);
  const graph = contacts(chart, initial);
  const rows = graph.map((_, i) => distances(graph, i));
  const arrivals = comparisonTimes(graph, rows);
  assert.deepEqual(census(rows), row.counts);
  assert.deepEqual(census(arrivals), row.comparisonCounts);

  const designs = level === 1 && seed === 881 ? original : [];
  const panels = designs.map(([s, r]) => counts(rows, rows, s, r));
  if (designs.length) assert.deepEqual(panels, [[28,25], [37,33], [42,38]]);
  assert.deepEqual(panels, row.panels);
  assert.deepEqual(designs.map(([s, r]) => counts(rows, arrivals, s, r)), row.contacts);
  if (level === 1 && retained.has(seed)) {
    assert(rows.every(d => d.every(Number.isFinite)));
    const [sources, readers, forecast] = retained.get(seed);
    const touched = new Set(sources.flatMap(i => [i >> 1, graph[i][i%2] >> 1]));
    assert(readers.every(h => !touched.has(h >> 1)));
    assert.deepEqual(counts(rows, arrivals, sources, readers), forecast);
    assert.deepEqual(row.retained, forecast);
    assert.notEqual(issuedHashes.get(seed), pages);
    issuedHashes.set(seed, pages);
  } else {
    assert.equal(row.retained, undefined);
  }
}
assert.equal(expected.size, 0);
console.log(runs.length, "Janus bookings, release digests, odd faces, and both source boundaries checked");
