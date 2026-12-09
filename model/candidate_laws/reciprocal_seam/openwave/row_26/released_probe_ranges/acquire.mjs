#!/usr/bin/env node
// Release a like neutral stock on a guide beside the weighed Level 202 source and read the guide stations.
// Run with Node 22+ on a byte-exact (LF) checkout of the pinned Large Defect Collider revision.
import assert from 'node:assert/strict';
import {createHash, randomBytes} from 'node:crypto';
import {existsSync, readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

export const COLLIDER = '6984338a4bc666d2dd3816012174076f7d137806';
const INPUTS = {
  'docs/LSS/electric-field.js': '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6',
  'docs/LSS/engine/lss.wasm': '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916',
  'docs/LSS/data/player-electric/face.json': 'b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4',
};
// Receipts of the two packages whose source this experiment continues.
const BOUND = {
  '../passive_weighing/source.json': 'fed83171c3aacbc6af6988c453cc50aafc4be42458e6ca236708ff2f9c906b93',
  '../tagged_mass_response/readings.json': '59b7ddfafa40ef24273e0428609dab362c56979b83f037b9d39cabad6762a85b',
};
const RELEASE = '20261203-electric-seams-v1', RUN = 'level202-r3000';
const MANIFEST = '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47';

const [colliderPath, mode = '--verify'] = process.argv.slice(2);
if (!colliderPath || !['--verify', '--write'].includes(mode)) {
  throw Error('Usage: node acquire.mjs COLLIDER_PATH [--verify|--write]');
}
const root = resolve(colliderPath);
const here = fileURLToPath(new URL('.', import.meta.url));
const sha256 = bytes => createHash('sha256').update(bytes).digest('hex');
const asset = name => readFileSync(resolve(root, name));
for (const [name, digest] of Object.entries(INPUTS)) assert.equal(sha256(asset(name)), digest, name);
const bound = name => {
  const bytes = readFileSync(resolve(here, name));
  assert.equal(sha256(bytes), BOUND[name], name);
  return JSON.parse(bytes);
};
const weighed = bound('../passive_weighing/source.json'), tagged = bound('../tagged_mass_response/readings.json');
const camera = JSON.parse(asset('docs/LSS/data/player-electric/face.json'));
assert.deepEqual([camera.release, camera.run], [RELEASE, RUN]);
for (const record of [weighed, tagged]) {
  assert.deepEqual([record.release, record.run, record.manifest_sha256, record.camera_sha256],
    [RELEASE, RUN, MANIFEST, INPUTS['docs/LSS/data/player-electric/face.json']]);
}
const {ElectricField, materialTerms, rational} = await import(pathToFileURL(resolve(root, 'docs/LSS/electric-field.js')).href);
const kernel = (await WebAssembly.instantiate(asset('docs/LSS/engine/lss.wasm'))).instance.exports;
const ascending = (a, b) => a - b;

// ---- wiring of the camera around the source and the two guides ---------------------------------
const rows = new Map(camera.nodes.map(row => [row[0], row]));
function neighbours(owner) {
  const row = rows.get(owner);
  assert(row, `owner ${owner} lies outside the camera`);
  return row[4].filter((peer, slot) => {
    if (peer === null) return false;
    const back = row[5][slot], other = rows.get(peer);
    assert(other, 'A required contact lies outside the camera');
    assert.deepEqual([other[4][back], other[5][back]], [owner, slot]);
    const live = (row[6][slot] >> 4) !== 3;
    assert.equal((other[6][back] >> 4) !== 3, live);
    if (live) assert.equal(other[8][back] + row[8][slot], 0);
    return live;
  }).sort(ascending);
}
function incident(owners) {
  const found = new Map();
  for (const a of owners) for (const b of neighbours(a)) {
    const edge = [a, b].sort(ascending);
    found.set(edge.join(','), edge);
  }
  return [...found.values()].sort(([a, b], [c, d]) => a - c || b - d);
}

const LOWER = 1597149962, BIRTH = 1597149965, HOME = 1597149967;
const DONORS = [1597149957, 1597149959, 1597149956];
const SITES = weighed.sites, BASIS = weighed.neutral_basis, CHAMBER = weighed.bonds;
const [CONTACT, MIRROR_CONTACT] = [BASIS[1], BASIS[3]];
const GUIDE = [1597149953, 1597149570, 1597149571, 1597149569, 1597149580];
const MIRROR_GUIDE = [1597149954, 1597149249, 1597149251, 1597149250, 1597149262];
assert.deepEqual([SITES[0], SITES[1], SITES[4]], [LOWER, BIRTH, HOME]);
assert.deepEqual(BASIS, [HOME, ...neighbours(HOME)]);
assert.deepEqual([BASIS[1], BASIS[2], BASIS[3]], [1597149964, BIRTH, 1597149966]);
assert.deepEqual(tagged.aperture_endpoint_order, SITES);
const path = homes => homes.slice(1).map((u, i) => [homes[i], u].sort(ascending));
const guideLine = (contact, guide) => {
  const occupied = new Set([...SITES, ...DONORS]);
  guide.forEach((u, i) => {
    const near = neighbours(u);
    assert(near.includes(i ? guide[i - 1] : contact), 'The guide leaves the enrolled contacts');
    // No guide home borders a home of the source other than through its bridge.
    assert.deepEqual(near.filter(v => occupied.has(v)), i ? [] : [contact]);
  });
  assert.equal(new Set(guide).size, guide.length);
  return {bridge: [contact, guide[0]].sort(ascending), bonds: path(guide)};
};
const LINE = guideLine(CONTACT, GUIDE), MIRROR_LINE = guideLine(MIRROR_CONTACT, MIRROR_GUIDE);
const INNER = [...SITES, ...DONORS, ...GUIDE, ...MIRROR_GUIDE];
// The complete release books every enrolled contact of an occupied home. Its second derivative needs every
// contact of the homes within one seam of the source, the donors and the guides.
const COMPLETE = [...new Set(INNER.flatMap(u => [u, ...neighbours(u)]))].sort(ascending);
const edges = incident(COMPLETE);
const edgeIndex = new Map(edges.map((edge, i) => [edge.join(','), i]));
const covered = [...new Set(edges.flat())].sort(ascending);
for (const bond of [...CHAMBER, LINE.bridge, ...LINE.bonds, MIRROR_LINE.bridge, ...MIRROR_LINE.bonds]) {
  assert(edgeIndex.has(bond.join(',')), 'A booked contact is not enrolled');
}
assert.deepEqual(CHAMBER, edges.filter(([a, b]) => SITES.includes(a) && SITES.includes(b)));

// ---- words, the kernel exchange and the declared material generator ---------------------------------
// A word is the stock at every covered home and the outward value of every seam, in thirds.
const wordKey = word => JSON.stringify([word.stocks, word.flux]);
function snapshot(stocks, field) {
  const pairs = [];
  for (const u of covered) if (stocks.get(BigInt(u))) pairs.push([u, stocks.get(BigInt(u))]);
  const flux = edges.map(([a, b]) => {
    const value = field.read(a, b);
    assert.equal(value.d, 1n);
    return Number(value.n);
  });
  return {stocks: pairs, flux};
}
function materialize(word) {
  const stocks = new Map(covered.map(u => [BigInt(u), 0]));
  for (const [u, label] of word.stocks) stocks.set(BigInt(u), label);
  return [stocks, new ElectricField(edges, [], edges.map(([a, b], i) => [a, b, rational(word.flux[i])]))];
}
function exchange(stocks, field, a, b) {
  const x = stocks.get(BigInt(a)), y = stocks.get(BigInt(b));
  assert.equal(kernel.electric_term_count(1, x, y), 1);
  const {term} = field.compare(kernel, 'exchange', stocks, a, b, 0);
  assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.coin, term.collar], [y, x, 2, null, null]);
  for (const u of [a, b]) assert.equal(field.enclosed([u]).n, BigInt(kernel.electric_charge_thirds(stocks.get(BigInt(u)))));
}
// The declared material action on a booked contact is `gain` times the squared load contrast plus
// (I - S)/2, with the signed swap S taken from the kernel. `column` returns twice its column.
function column(word, active, gain = 8) {
  const [stocks] = materialize(word), outcomes = [];
  let load = 0;
  for (const [a, b] of active) {
    const x = stocks.get(BigInt(a)), y = stocks.get(BigInt(b));
    if (x === y) continue;
    load += Number((x === 0) !== (y === 0));
    const [branch, field] = materialize(word);
    exchange(branch, field, a, b);
    outcomes.push(snapshot(branch, field));
  }
  return {diagonal: 2 * gain * load + outcomes.length, outcomes};
}
// Two like stocks: the kernel exchange returns the same word with unit amplitude, so S = I and their contact carries no term.
for (const label of [0, 4]) {
  const [term] = materialTerms(kernel, 'exchange', label, label);
  assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.changeThirds], [label, label, 2, 0]);
}
function closure(starts, active, expected, gain = 8) {
  const queue = [], seen = new Map();
  const push = word => {
    const key = wordKey(word);
    if (!seen.has(key)) { seen.set(key, queue.length); queue.push(word); }
  };
  starts.forEach(push);
  const columns = [];
  for (let i = 0; i < queue.length; i++) {
    const spec = column(queue[i], active, gain);
    spec.outcomes.forEach(push);
    assert(queue.length <= expected, 'A word left the booked contacts');
    columns.push(spec);
  }
  assert.equal(queue.length, expected);
  const diagonal = columns.map(c => c.diagonal);
  const exchanges = columns.map(c => c.outcomes.map(w => seen.get(wordKey(w))).sort(ascending));
  exchanges.forEach((list, i) => {
    assert.equal(new Set(list).size, list.length);
    for (const j of list) assert(exchanges[j].includes(i), 'An exchange has no inverse');
  });
  const keys = queue.map(wordKey);
  const lines = keys.map((key, i) => `${key}|${diagonal[i]}|${exchanges[i].map(j => keys[j]).sort().join(';')}`).sort();
  return {words: queue, index: seen, diagonal, exchanges, digest: sha256(lines.join('\n'))};
}

// ---- the herald and the four opening words of the weighed source ---------------------------------
function opening(destination) {
  const stocks = new Map(covered.map(u => [BigInt(u), 0]));
  stocks.set(BigInt(BIRTH), 6);
  DONORS.forEach((u, i) => stocks.set(BigInt(u), i + 1));
  const chain = [BIRTH, ...DONORS];
  const field = new ElectricField(edges, [], DONORS.map((u, i) => [chain[i], u, rational(i - 3)]));
  const branches = materialTerms(kernel, 'repair', 6, 0).map((term, i) => [term, i])
    .filter(([t]) => t.left === 5 && t.right === 4 && t.coin === 0);
  assert.equal(branches.length, 1);
  const {term} = field.compare(kernel, 'repair', stocks, BIRTH, HOME, branches[0][1]);
  assert.deepEqual([term.collar, term.amplitudeHalves, term.changeThirds], [2, -1, 0]);
  exchange(stocks, field, BIRTH, LOWER);
  if (destination !== HOME) exchange(stocks, field, HOME, destination);
  return snapshot(stocks, field);
}
const OPENING = BASIS.map(opening);
const stockAt = (word, u) => (word.stocks.find(([site]) => site === u) ?? [u, 0])[1];
const occupiedHomes = word => word.stocks.map(([u]) => u);
OPENING.forEach((word, i) => {
  assert.deepEqual(word.flux, OPENING[0].flux);
  assert.deepEqual(word.stocks.map(([, label]) => label).sort(ascending), [1, 2, 3, 4, 5]);
  assert.deepEqual([stockAt(word, LOWER), stockAt(word, BASIS[i])], [5, 4]);
});
const fluxSquares = word => word.flux.reduce((sum, value) => sum + value * value, 0);
assert.equal(fluxSquares(OPENING[0]), 23);

// The complete material generator of the five stocks on the opening words, and the six-contact chamber:
// both equal the receipt of the passive weighing, which a different kernel revision produced.
const complete = OPENING.map(word => column(word, incident(occupiedHomes(word))));
const fullMaterialTwice = OPENING.map((w, i) => complete.map(({diagonal, outcomes}, j) =>
  Number(i === j) * diagonal - outcomes.filter(v => wordKey(v) === wordKey(w)).length));
assert.deepEqual(fullMaterialTwice, weighed.full_material_twice);
const chamber = closure([OPENING[0]], CHAMBER, 42);
const pairWord = ([i, j]) => {
  const found = chamber.words.filter(w => stockAt(w, SITES[i]) === 5 && stockAt(w, SITES[j]) === 4);
  assert.equal(found.length, 1);
  return chamber.index.get(wordKey(found[0]));
};
const ordered = weighed.pairs.map(pairWord), rank = new Map(ordered.map((n, i) => [n, i]));
assert.deepEqual(ordered.map(n => chamber.diagonal[n]), weighed.chamber_twice_diagonal);
assert.deepEqual(ordered.map(n => chamber.exchanges[n].map(m => rank.get(m)).sort(ascending)), weighed.chamber_exchanges);
assert.deepEqual(OPENING.map(w => rank.get(chamber.index.get(wordKey(w)))), weighed.opening_indices);

// The two side homes of the neutral member are leaves of one home. Exchanging them fixes the chamber
// generator, the complete source energy and the accepted endings of both exterior charge stations.
const mirrorSite = i => ({5: 6, 6: 5})[i] ?? i;
const mirrored = weighed.pairs.map(([i, j]) => weighed.pairs.findIndex(([a, b]) => a === mirrorSite(i) && b === mirrorSite(j)));
mirrored.forEach((m, n) => {
  assert.equal(weighed.chamber_twice_diagonal[m], weighed.chamber_twice_diagonal[n]);
  assert.deepEqual(weighed.chamber_exchanges[n].map(k => mirrored[k]).sort(ascending), weighed.chamber_exchanges[m]);
});
for (const accepted of weighed.side_indices) assert.deepEqual(accepted.map(n => mirrored[n]).sort(ascending), accepted);
const codeMirror = [0, 3, 2, 1];
assert.deepEqual(weighed.opening_indices.map(n => mirrored[n]), codeMirror.map(i => weighed.opening_indices[i]));
assert.deepEqual(codeMirror.map(i => codeMirror.map(j => fullMaterialTwice[i][j])), fullMaterialTwice);
// Each clock hand of the weighing is booked on one contact of the lower charge and a side receiver.
// It reads the same two levels and the same seam value on all four opening words.
for (const receiver of weighed.side_receivers) for (const word of OPENING) {
  const seam = [LOWER, receiver].sort(ascending), {diagonal, outcomes} = column(word, [seam]);
  assert.deepEqual([diagonal, outcomes.length], [17, 1]);
  assert.equal(Math.abs(outcomes[0].flux[edgeIndex.get(seam.join(','))]), 3);
}

// ---- the released stock: placement, booked contacts and the complete station record ------------------
// The second upper single is placed by the controller on a vacant guide home. It is neutral, so no seam changes.
function place(word, u) {
  assert.equal(stockAt(word, u), 0);
  const placed = {stocks: [...word.stocks, [u, 4]].sort(([a], [b]) => a - b), flux: word.flux};
  const [stocks, field] = materialize(placed);
  assert.equal(field.enclosed([u]).n, BigInt(kernel.electric_charge_thirds(stocks.get(BigInt(u)))));
  return placed;
}
const workTwice = (word, u) => column(place(word, u), incident(occupiedHomes(place(word, u)))).diagonal
  - column(word, incident(occupiedHomes(word))).diagonal;

const PACKETS = [1, 2, 3];

// ---- the complete release: every enrolled contact of an occupied home is live -------------------------
// Under this booking the four opening words carry the complete source energy that the passive weighing reads.
// The reachable words do not close, and the second derivative at release needs two applications of H.
function applyComplete(vector) {
  const out = new Map();
  const add = (word, value) => {
    const key = wordKey(word), cell = out.get(key);
    if (cell) cell.value += value; else out.set(key, {word, value});
  };
  for (const {word, value} of vector.values()) {
    const homes = occupiedHomes(word);
    for (const u of homes) assert(COMPLETE.includes(u), 'A stock left the homes whose contacts are complete');
    const {diagonal, outcomes} = column(word, incident(homes));
    add(word, diagonal * value / 2);
    for (const other of outcomes) add(other, -value / 2);
  }
  return out;
}
function completeSecond(packet) {
  const chains = OPENING.map(word => {
    const start = new Map();
    for (const u of [GUIDE[packet - 1], GUIDE[packet]]) {
      const placed = place(word, u);
      start.set(wordKey(placed), {word: placed, value: 1});
    }
    const once = applyComplete(start);
    return [start, once, applyComplete(once)];
  });
  const sign = word => Number(stockAt(word, GUIDE[packet - 1]) === 4) - Number(stockAt(word, GUIDE[packet]) === 4);
  const dot = (left, right) => {
    let total = 0;
    for (const [key, {word, value}] of left) if (right.has(key)) total += value * sign(word) * right.get(key).value;
    return total;
  };
  // d^2/dt^2 <n(k) - n(k+1)> at release = -<[H, [H, N]]> on the symmetric release, a 4 x 4 matrix on the opening words.
  return chains.map(a => chains.map(b => -(dot(a[0], b[2]) - 2 * dot(a[1], b[1]) + dot(a[2], b[0])) / 2));
}
const completeRelease = Object.fromEntries(PACKETS.map(packet => [packet, completeSecond(packet)]));
// A planted term adds an energy `planted[m]` for an upper single at station m, counted only while an upper
// single sits at the home `gate` when a gate is given.
function apparatus(name, guide, live, expected, {gain = 8, planted = null, gate = null} = {}) {
  const starts = OPENING.flatMap(word => guide.slice(0, 4).map(u => place(word, u)));
  const {words, index, diagonal, exchanges, digest} = closure(starts, live, expected, gain);
  const twice = diagonal.map((d, n) => d + (planted && (gate === null || stockAt(words[n], gate) === 4)
    ? 2 * guide.reduce((sum, u, m) => sum + (stockAt(words[n], u) === 4 ? planted[m] : 0), 0) : 0));
  const electric = words.map(fluxSquares);
  const pattern = words.map(w => guide.reduce((mask, u, m) => mask | (stockAt(w, u) === 4 ? 1 << m : 0), 0));
  const start = (i, u) => index.get(wordKey(place(OPENING[i], u)));
  return {name, guide, live, gain, planted, size: words.length, digest, twice, exchanges, pattern, start,
    electric: [Math.min(...electric), Math.max(...electric)]};
}

// exp(-i t H) on a real symmetric H = (D - A)/2 by short Taylor segments about the spectral centre.
function evolve({twice, exchanges}, real, imag, action) {
  const size = twice.length;
  const top = Math.max(...twice.map((d, i) => d + exchanges[i].length));
  const centre = top / 2, steps = Math.max(1, Math.ceil(action * centre / 2)), h = action / (2 * steps);
  for (let step = 0; step < steps; step++) {
    let re = real, im = imag;
    const nextRe = [...real], nextIm = [...imag];
    for (let n = 1; n <= 26; n++) {
      const tr = Array(size), ti = Array(size);
      for (let i = 0; i < size; i++) {
        let r = (twice[i] - centre) * re[i], z = (twice[i] - centre) * im[i];
        for (const j of exchanges[i]) { r -= re[j]; z -= im[j]; }
        tr[i] = h * z / n; ti[i] = -h * r / n;
        nextRe[i] += tr[i]; nextIm[i] += ti[i];
      }
      re = tr; im = ti;
    }
    real = nextRe; imag = nextIm;
  }
  const norm = real.reduce((sum, r, i) => sum + r * r + imag[i] * imag[i], 0);
  assert(Math.abs(norm - 1) < 1e-12, 'The propagation lost its norm');
  return {real, imag};
}
// The symmetric release on guide homes k and k+1 for each opening word, and its record at one action:
// for every pattern of upper singles on the five stations, the 4 x 4 effect on the opening words.
function effects(bench, packet, action) {
  const waves = BASIS.map((_, i) => {
    const real = Array(bench.size).fill(0), imag = Array(bench.size).fill(0);
    for (const u of [bench.guide[packet - 1], bench.guide[packet]]) real[bench.start(i, u)] = Math.SQRT1_2;
    return evolve(bench, real, imag, action);
  });
  const table = new Map();
  for (let n = 0; n < bench.size; n++) {
    const mask = bench.pattern[n];
    if (!table.has(mask)) table.set(mask, BASIS.map(() => BASIS.map(() => [0, 0])));
    const effect = table.get(mask);
    for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) {
      effect[i][j][0] += waves[i].real[n] * waves[j].real[n] + waves[i].imag[n] * waves[j].imag[n];
      effect[i][j][1] += waves[i].real[n] * waves[j].imag[n] - waves[i].imag[n] * waves[j].real[n];
    }
  }
  return table;
}
const fixed = x => Number(x.toFixed(15));
// Mean number of upper singles at each station for each sharp opening word, and the Hermitian 4 x 4 matrix
// of the inward reading n(k) - n(k+1) on the opening words. Off the diagonal it vanishes while the source is held.
function summary(table, packet) {
  const entry = (m, i, j) => {
    let re = 0, im = 0;
    for (const [mask, effect] of table) if (mask >> m & 1) { re += effect[i][j][0]; im += effect[i][j][1]; }
    return [re, im];
  };
  const stations = GUIDE.map((_, m) => BASIS.map((__, i) => fixed(entry(m, i, i)[0])));
  const inward = BASIS.map((_, i) => BASIS.map((__, j) => {
    const [a, b] = [entry(packet - 1, i, j), entry(packet, i, j)];
    return [fixed(a[0] - b[0]), fixed(a[1] - b[1])];
  }));
  return {stations, inward};
}

const fraction = text => { const [n, d = 1] = String(text).split('/').map(Number); return n / d; };
const LIVE = {
  held: [LINE.bridge, ...LINE.bonds],
  released: [...CHAMBER, LINE.bridge, ...LINE.bonds].sort(([a, b], [c, d]) => a - c || b - d),
  shutter: LINE.bonds,
  mirror: [MIRROR_LINE.bridge, ...MIRROR_LINE.bonds],
};
// Two terms that the controller inserts on the held booking, both outside the declared form. The station check is
// an on-site energy of an upper single on the guide stations, the same for every source word, whose step from
// station j to j+1 is 35/(2 j^2). The planted tail takes the steps from station 2 on and counts them only while an
// upper single sits at the contact home: a coupling of the contact home to stations beyond its contact. With the
// contact coefficient of the first release it gives the standard step the leading coefficients 35/2, 35/8 and 35/18.
const PLANTED_STEP = 35 / 2;
const PLANTED = {station_check: {first: 1, gate: null}, planted_tail: {first: 2, gate: CONTACT}};
const potential = first => GUIDE.map((_, m) => Array.from({length: m}, (__, j) => (j + 1 < first ? 0 : PLANTED_STEP / (j + 1) ** 2))
  .reduce((a, b) => a + b, 0));
const benches = {
  held: apparatus('held', GUIDE, LIVE.held, 33),
  released: apparatus('released', GUIDE, LIVE.released, 660),
  shutter: apparatus('shutter', GUIDE, LIVE.shutter, 20),
  mirror: apparatus('mirror', MIRROR_GUIDE, LIVE.mirror, 33),
  half_load: apparatus('half_load', GUIDE, LIVE.held, 33, {gain: 4}),
  ...Object.fromEntries(Object.entries(PLANTED).map(([name, {first, gate}]) =>
    [name, apparatus(name, GUIDE, LIVE.held, 33, {planted: potential(first), gate})])),
};
// The neutral stock writes no flux: on the held source every word keeps the electric reading 23/18.
for (const name of ['held', 'shutter', 'mirror', 'half_load', ...Object.keys(PLANTED)]) assert.deepEqual(benches[name].electric, [23, 23]);

const ACTIONS = ['1/32', '1/16', '1/8', '1/4', '1/2', '1'];
const transcripts = {};
for (const [name, bench] of Object.entries(benches)) {
  transcripts[name] = {};
  for (const packet of PACKETS) {
    transcripts[name][packet] = {};
    for (const action of ACTIONS) transcripts[name][packet][action] = summary(effects(bench, packet, fraction(action)), packet);
  }
}

// ---- cohorts of the held source and the records of the blind reader ------------------------------
// Density operators on the opening words [home, contact home, birth home, mirror home], as weighted pure states.
// A weight is a rational. An amplitude is a rational, or a rational times i written with a leading "i".
const COHORTS = {
  reference: [['1', ['1', '0', '0', '0']]],
  contact_standard: [['1', ['0', '1', '0', '0']]],
  birth: [['1', ['0', '0', '1', '0']]],
  mirror_side: [['1', ['0', '0', '0', '1']]],
  contact_side: [['1', ['0', '1', '0', '0']]],
  side_aligned: [['1', ['3/5', '4/5', '0', '0']]],
  side_reversed: [['1', ['3/5', '-4/5', '0', '0']]],
  mirror_aligned: [['1', ['3/5', '0', '0', '4/5']]],
  complex_mixture: [['2/3', ['1/2', '1/2', '1/2', 'i/2']], ['1/3', ['1/2', '1/2', 'i/2', 'i/2']]],
  birth_contact_mixture: [['1/2', ['0', '0', '1', '0']], ['1/2', ['0', '1', '0', '0']]],
};
const amplitude = text => text.startsWith('i') ? [0, fraction(text.replace('i', '1'))] : [fraction(text), 0];
const STANDARDS = {reference: 'reference', contact_standard: 'contact'};
const ROLES = {
  calibration: [1, '1/8'], held_dwell: [1, '1/2'], held_outer: [2, '1/8'], held_outer_dwell: [2, '1/2'],
};
function density(cohort) {
  const rho = BASIS.map(() => BASIS.map(() => [0, 0]));
  for (const [share, word] of COHORTS[cohort]) {
    const weight = fraction(share), psi = word.map(amplitude);
    for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) {
      rho[i][j][0] += weight * (psi[i][0] * psi[j][0] + psi[i][1] * psi[j][1]);
      rho[i][j][1] += weight * (psi[i][1] * psi[j][0] - psi[i][0] * psi[j][1]);
    }
  }
  return rho;
}
// tr(rho M) for rho_ij = psi_i conj(psi_j) and M_ij = sum_n conj(phi_i[n]) phi_j[n].
const expectation = (rho, effect) => {
  let total = 0;
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) total += rho[j][i][0] * effect[i][j][0] - rho[j][i][1] * effect[i][j][1];
  return total;
};
const PATTERNS = [...new Set(benches.held.pattern)].sort(ascending);
assert.equal(PATTERNS.length, 16);
const saltFile = resolve(here, 'setting-key.json');
const salt = mode === '--write' && !existsSync(saltFile) ? randomBytes(16).toString('hex') : JSON.parse(readFileSync(saltFile)).salt;
const token = (...parts) => sha256(JSON.stringify([salt, ...parts])).slice(0, 12);
const records = [], withheld = [], settings = [];
for (const cohort of Object.keys(COHORTS)) {
  const rho = density(cohort);
  for (const [role, [packet, action]] of Object.entries(ROLES)) {
    const table = effects(benches.held, packet, fraction(action));
    const outcomes = {};
    for (const mask of PATTERNS) outcomes[mask.toString(2).padStart(5, '0')] = fixed(expectation(rho, table.get(mask)));
    const row = {id: token(cohort, role), cohort: token('cohort', cohort), role, standard: STANDARDS[cohort] ?? null, outcomes};
    (cohort in STANDARDS || role === 'calibration' ? records : withheld).push(row);
    settings.push({id: row.id, cohort: row.cohort, name: cohort, role, packet, action});
  }
}
const byId = (a, b) => a.id < b.id ? -1 : 1;
const key = {
  salt, basis: BASIS, contact_home: CONTACT,
  roles: Object.fromEntries(Object.entries(ROLES).map(([role, [packet, action]]) => [role, {packet, action}])),
  cohorts: Object.fromEntries(Object.entries(COHORTS).map(([name, mixture]) => [name, {
    token: token('cohort', name), standard: STANDARDS[name] ?? null,
    mixture: mixture.map(([weight, amplitudes]) => ({weight, amplitudes})),
  }])),
  records: settings.sort(byId),
};
// Stations read patterns as bit strings: the leftmost character is the fifth station, the rightmost the first.
const observations = {
  release: RELEASE, run: RUN, collider_commit: COLLIDER, stations: GUIDE,
  pattern_order: 'characters from left to right: stations 5, 4, 3, 2, 1; 1 marks an upper single at the station',
  probability_allowance: 1e-12, records: records.sort(byId),
};
const held = {probability_allowance: 1e-12, records: withheld.sort(byId)};

// ---- the source map ---------------------------------------------------------------------------
const sourceMap = {
  release: RELEASE, run: RUN, manifest_sha256: MANIFEST, collider_commit: COLLIDER, inputs: INPUTS, bound_receipts: BOUND,
  lower_charge: LOWER, birth_home: BIRTH, neutral_home: HOME, donors: DONORS, chamber_sites: SITES, neutral_basis: BASIS,
  contact_home: CONTACT, mirror_contact_home: MIRROR_CONTACT, guide: GUIDE, mirror_guide: MIRROR_GUIDE,
  wiring: {owners: covered, contacts: edges, homes_with_every_contact: COMPLETE},
  opening_words: OPENING, full_material_twice: fullMaterialTwice, electric_thirds_squared: fluxSquares(OPENING[0]),
  chamber: {contacts: CHAMBER, words: chamber.words.length, columns_sha256: chamber.digest,
    equals_passive_weighing: true, mirror_fixes_generator_energy_and_both_stations: true},
  source_energy_twice_under_booking: {
    held: OPENING.map(word => column(word, [LINE.bridge, ...LINE.bonds]).diagonal),
    chamber: OPENING.map(word => column(word, CHAMBER).diagonal),
    released: OPENING.map(word => column(word, [...CHAMBER, LINE.bridge, ...LINE.bonds]).diagonal),
    complete: OPENING.map(word => column(word, incident(occupiedHomes(word))).diagonal),
  },
  complete_release_second_derivative: completeRelease,
  placement_work_twice: Object.fromEntries(GUIDE.slice(0, 3).map(u => [u, OPENING.map(word => workTwice(word, u))])),
  planted_step: PLANTED_STEP,
  planted: Object.fromEntries(Object.entries(PLANTED).map(([name, {first, gate}]) =>
    [name, {first_step: first, gate, potential: potential(first).map(fixed)}])),
  benches: Object.fromEntries(Object.entries(benches).map(([name, b]) => [name, {
    guide: b.guide, live: b.live, load_gain: b.gain, words: b.size, columns_sha256: b.digest, electric_thirds_squared: b.electric,
  }])),
  packets: PACKETS, actions: ACTIONS,
};

const outputs = {
  'source-map.json': sourceMap, 'transcripts.json': transcripts, 'observations.json': observations,
  'withheld.json': held, 'setting-key.json': key,
};
// One line for each bench, release and action keeps the transcripts readable.
const lines = (value, depth) => depth === 0 ? JSON.stringify(value) : '{\n' + Object.entries(value)
  .map(([name, inner]) => `${' '.repeat(4 - depth)}${JSON.stringify(name)}: ${lines(inner, depth - 1)}`).join(',\n')
  + `\n${' '.repeat(3 - depth)}}`;
for (const [name, value] of Object.entries(outputs)) {
  const file = resolve(here, name);
  const text = (name === 'transcripts.json' ? lines(value, 3) : JSON.stringify(value, null, 1)) + '\n';
  if (mode === '--write') writeFileSync(file, text);
  else assert.deepEqual(JSON.parse(readFileSync(file)), JSON.parse(text), `${name} differs from the acquisition`);
}
console.log(`${mode === '--write' ? 'Wrote' : 'Verified'} the source map, ${Object.keys(benches).length} benches, `
  + `${records.length} reader records and ${withheld.length} withheld records on Collider ${COLLIDER.slice(0, 8)}.`);
