#!/usr/bin/env node
// Read four exchange hands, a light echo and a material tag on matched copies of the guarded Level 202 source.
// Run with Node 22+ on a byte-exact (LF) checkout of the pinned Large Defect Collider revision.
import assert from 'node:assert/strict';
import {createHash, randomBytes} from 'node:crypto';
import {existsSync, readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

export const COLLIDER = '6984338a4bc666d2dd3816012174076f7d137806';
const INPUTS = {
  'docs/LSS/electric-field.js': '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6',
  'docs/LSS/native-settlement.js': '7bd692b9b90cf0adfe6db1a13e312921e8e8742a1aa9a33de92792a05780b56c',
  'docs/LSS/native-preparation.js': 'f9237f597def927d38e59119106f3dc833ffd17a07743161613564a35e65fed6',
  'docs/LSS/whole-sphere.js': '6dc15e5caa1d1525ed6de7e2e799b5001f9644f5be9f472c3cc607380afe34c3',
  'docs/LSS/sphere-frame.js': '4a71efb45a73dc566d33c6e50009900f95ee7dc16f7dbeee9fe1f661f537efb0',
  'docs/LSS/sphere-geometry.js': '6f9fee813ea1e3665991391be7ca8934a71d87e36f6ccf8a54224ab68dc45bdf',
  'docs/LSS/causal-set.js': '0634517d1292858762860dd4e4392dddc95a2f5d69a20031c44846055a949532',
  'docs/LSS/engine/lss.wasm': '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916',
  'docs/LSS/engine/module.json': '290d84c11a72190aad6bb80e50afdcc182e6bad82bf3468ad827a7b936c65345',
};
// Inputs of this repository: the archived enrollment of the aperture and the roles of the six-owner source.
const RECORDS = {
  '../localized_paths/material.json': '15aa997ad9e757d238c8da4db8abc449bf5c485e1d181c5ed8815acafc5398a7',
  '../../row_26/guard_reconstruction/sphere-transfer.json': '188dde7d18a526841930233a12b2dbe365e958ec61564c894677d8b9fa7bfb4d',
};

const [colliderPath, mode = '--verify'] = process.argv.slice(2);
if (!colliderPath || !['--verify', '--write'].includes(mode)) {
  throw Error('Usage: node acquire.mjs COLLIDER_PATH [--verify|--write]');
}
const root = resolve(colliderPath);
const here = fileURLToPath(new URL('.', import.meta.url));
const sha256 = bytes => createHash('sha256').update(bytes).digest('hex');
const bytes = name => readFileSync(resolve(root, name));
for (const [name, digest] of Object.entries(INPUTS)) assert.equal(sha256(bytes(name)), digest, name);
const record = name => {
  const data = readFileSync(resolve(here, name));
  assert.equal(sha256(data), RECORDS[name], name);
  return JSON.parse(data);
};
const loadModule = name => import(pathToFileURL(resolve(root, name)).href);
const {ElectricField, materialTerms, rational, showFraction} = await loadModule('docs/LSS/electric-field.js');
const {nativeRegion, settle} = await loadModule('docs/LSS/native-settlement.js');
const {registeredSeeds} = await loadModule('docs/LSS/native-preparation.js');
const kernel = (await WebAssembly.instantiate(bytes('docs/LSS/engine/lss.wasm'))).instance.exports;

// ---- frozen design ---------------------------------------------------------------------------------
const GUARD = 1597173357, RESERVOIR = 1597173352, ROUTE = [GUARD, 1597173354, 1597173355, RESERVOIR];
const HEADS = [[1597173358, 1597173353], [1597173356, 1597173345], [1597173371, 1597173369]]; // sender, near, far
const HANDS = [[1597173359, GUARD], [1597173354, GUARD], [1597173349, GUARD], [1597173358, 1597173353]];
const TAG = {launch: [1597173356, 1597173359], contact: [GUARD, 1597173359]};
const ORIENTATIONS = [[0, 0], [0, 1], [1, 0], [1, 1]], ARCHIVED = '1,1';
const CHARGE = [0, 1, 1, 1, 0, -3, -3], LOAD = [0, 1, 1, 1, 1, 1, 2], KAPPA = 8, UPPER = 4, DOUBLE = 6;
const DEPTH = 6, HORIZON = 15, RADIUS = 110;
// One landmark of a station's reference hand books one field update and pi/24 of exchange exposure.
const VISITS = [0, 12, 8, 15], EXPOSURE = Math.PI / 24;
const PLANTED = {cadence: 2, wait: 1, detuning: 1};
const SPLIT = Math.PI / 3, STENCIL = [1, 2, 3, 4, 6, 8].map(k => k * Math.PI / 16);

// ---- the region of Level 202 from the registered seed, against the archived enrollment -------------
const archive = record('../localized_paths/material.json'), source = record('../../row_26/guard_reconstruction/sphere-transfer.json');
assert.equal(archive.release, '20261203-electric-seams-v1');
const region = nativeRegion({level: 202, seed: registeredSeeds.level202, center: GUARD, radius: RADIUS}), settled = settle(region);
const slotRows = owner => {
  const i = region.find(owner);
  assert.ok(i >= 0, 'owner outside the replayed region: ' + owner);
  return [0, 1, 2].map(s => [region.keys[region.peers[3 * i + s]], settled.ranks[3 * i + s]]);
};
for (const [owner, row] of archive.rows) assert.deepEqual(slotRows(owner), row, 'archived enrollment of owner ' + owner);
// The registered runs settle a region with a rim of 96 gateways. The aperture lies that far inside the replay.
const apertureRadius = Math.max(...archive.rows.map(([owner]) => region.ring[region.find(owner)]));
assert.ok(apertureRadius + 96 <= RADIUS, 'the rim of the replayed region is too narrow');
const at = owner => slotRows(owner).filter(([, rank]) => rank > 0).map(([peer]) => peer).sort((a, b) => a - b);
const seam = (a, b) => a < b ? [a, b] : [b, a], seamKey = (a, b) => seam(a, b).join(',');

// The faces of the aperture: every face of six enrolled seams within six layers of the three signal
// contacts and of the sender's enrolled ports, walked in the cyclic port order of the screen.
function rightFace(a, b) {
  const start = [a, b], ring = [];
  for (let k = 0; k < 6; k++) {
    ring.push(a);
    const peers = slotRows(b).map(([peer]) => peer);
    [a, b] = [b, peers[(peers.indexOf(a) + 1) % 3]];
    if (a === start[0] && b === start[1]) {
      const off = ring.indexOf(Math.min(...ring));
      return [...ring.slice(off), ...ring.slice(0, off)];
    }
  }
  throw Error('Invalid physical face');
}
const enrolled = (a, b) => at(a).includes(b) && at(b).includes(a);
const sides = face => face.map((a, i) => [a, face[(i + 1) % face.length]]);
const mouths = slotRows(HEADS[0][0]).filter(([, rank]) => rank > 0).map(([peer]) => [HEADS[0][0], peer]);
const faceSet = new Map();
for (const start of [...HEADS, ...mouths]) {
  const reached = new Set([seamKey(...start)]);
  let front = [seam(...start)];
  for (let layer = 0; layer < DEPTH; layer++) {
    const after = [];
    for (const [a, b] of front) for (const [u, v] of [[a, b], [b, a]]) {
      const face = rightFace(u, v);
      if (!sides(face).every(([x, y]) => enrolled(x, y))) continue;
      faceSet.set(face.join(','), face);
      for (const [x, y] of sides(face)) if (!reached.has(seamKey(x, y))) { reached.add(seamKey(x, y)); after.push(seam(x, y)); }
    }
    front = after;
  }
}
const lex = (x, y) => { for (let i = 0; i < x.length; i++) if (x[i] !== y[i]) return x[i] - y[i]; return 0; };
const FACES = [...faceSet.values()].sort(lex);
const EDGES = [...new Map(FACES.flatMap(face => sides(face).map(([a, b]) => [seamKey(a, b), seam(a, b)]))).values()].sort(lex);
assert.deepEqual([FACES.length, EDGES.length], [20, 93]);
const onChart = new Set(EDGES.map(([a, b]) => seamKey(a, b)));

// ---- the preparation: two births, their charge references and one vacancy ---------------------------
const [hub, left, shared, nextHub, right, privateGuard] = source.level202.roles;
assert.equal(shared, GUARD);
const SCHEDULE = [[hub, privateGuard], [hub, shared], [hub, left], [nextHub, shared], [nextHub, right]];
const BIRTHS = [SCHEDULE[2], SCHEDULE[4]], DONORS = source.level202.charge_matched_reference.positive_charge_owners;
const canonical = state => JSON.stringify([
  Object.entries(state.stocks).filter(([, s]) => s !== UPPER).map(([u, s]) => [Number(u), s]).sort(lex),
  Object.entries(state.field).filter(([, f]) => f !== 0).map(([k, f]) => [k.split(',').map(Number), f]).sort((x, y) => lex(x[0], y[0])),
  state.collars]);
const stockAt = (state, owner) => state.stocks[owner] ?? UPPER;
function put(wave, state, amp) {
  const key = canonical(state), old = wave.get(key);
  wave.set(key, {state, amp: (old ? old.amp : 0) + amp});
}
// One registered comparison of the shipped kernel on the seam of a and b, applied to every term of the wave.
function images(state, a, b, operation) {
  const key = seamKey(a, b), sign = a < b ? 1 : -1, prior = (state.field[key] ?? 0) * sign;
  return materialTerms(kernel, operation, stockAt(state, a), stockAt(state, b)).map(term => [{
    stocks: {...state.stocks, [a]: term.left, [b]: term.right},
    field: {...state.field, [key]: sign * (prior + term.changeThirds)},
    collars: term.coin === null ? state.collars : [...state.collars, [term.coin, term.collar]],
  }, term.amplitudeHalves / 2]);
}
function stroke(wave, [a, b], operation) {
  const result = new Map();
  for (const {state, amp} of wave.values()) for (const [next, factor] of images(state, a, b, operation)) put(result, next, amp * factor);
  let norm = 0;
  for (const {amp} of result.values()) norm += amp * amp;
  assert.equal(norm, 1, 'lost a coherent branch');
  return result;
}
function opening(signs, vacancy) {
  const stocks = Object.fromEntries(DONORS.map(u => [u, 1])), field = {};
  stocks[vacancy] = 0;
  BIRTHS.forEach(([a, b], i) => {
    const double = signs[i] ? a : b, own = DONORS.slice(3 * i, 3 * i + 3), previous = new Map([[double, null]]);
    [stocks[a], stocks[b]] = signs[i] ? [DOUBLE, 0] : [0, DOUBLE];
    for (let front = [double]; !own.every(u => previous.has(u));) {
      const after = [];
      for (const u of front) for (const v of at(u)) if (!previous.has(v)) { previous.set(v, u); after.push(v); }
      assert.ok(after.length, 'disjoint compensation circuit');
      front = after;
    }
    for (let u of own) while (u !== double) {
      const v = previous.get(u), key = seamKey(u, v);
      field[key] = (field[key] ?? 0) + (u < v ? 1 : -1);
      u = v;
    }
  });
  const divergence = new Map();
  for (const [key, value] of Object.entries(field)) {
    const [a, b] = key.split(',').map(Number);
    divergence.set(a, (divergence.get(a) ?? 0) + value);
    divergence.set(b, (divergence.get(b) ?? 0) - value);
  }
  for (const u of new Set([...divergence.keys(), ...Object.keys(stocks).map(Number)])) {
    assert.equal(divergence.get(u) ?? 0, CHARGE[stocks[u] ?? UPPER], 'unbalanced field at ' + u);
  }
  let wave = new Map();
  put(wave, {stocks, field, collars: []}, 1);
  for (const pair of SCHEDULE) wave = stroke(wave, pair, 'repair');
  assert.equal(wave.size, 16);
  return wave;
}
const hops = ROUTE.slice(1).map((b, i) => [ROUTE[i], b]), TOUR = [...hops, ...hops.slice(0, -1).reverse()];
function moveVacancy(wave) {
  let moved = wave;
  for (const pair of TOUR) moved = stroke(moved, pair, 'exchange');
  // The tour is a transposition of the stocks of the reservoir and the guard and changes no other record.
  const expected = new Map();
  for (const {state, amp} of wave.values()) {
    put(expected, {...state, stocks: {...state.stocks, [RESERVOIR]: stockAt(state, GUARD), [GUARD]: stockAt(state, RESERVOIR)}}, amp);
  }
  assert.deepEqual([...moved.keys()].sort(), [...expected.keys()].sort());
  for (const [key, {amp}] of moved) assert.equal(amp, expected.get(key).amp);
  return moved;
}
const fraction = x => {
  let d = 1;
  while (!Number.isInteger(x * d)) { d *= 2; assert.ok(d <= 2 ** 20); }
  return d === 1 ? String(x) : x * d + '/' + d;
};
const waveDigest = wave => sha256(JSON.stringify([...wave.entries()].map(([key, {amp}]) => [key, fraction(amp)]).sort((x, y) => x[0] < y[0] ? -1 : 1)));

// The source meter: electric storage, load contrast and odd exchange on every bond of a touched owner.
function energy(wave) {
  const touched = new Set();
  for (const {state} of wave.values()) for (const [u, s] of Object.entries(state.stocks)) if (s !== UPPER) touched.add(Number(u));
  const bonds = [...new Map([...touched].flatMap(u => at(u).map(v => [seamKey(u, v), seam(u, v)]))).values()];
  const budget = {electric: 0, load: 0, exchange: 0};
  for (const {state, amp} of wave.values()) {
    for (const value of Object.values(state.field)) budget.electric += amp * amp * value * value / 2;
    for (const [a, b] of bonds) {
      budget.load += amp * amp * KAPPA * (LOAD[stockAt(state, a)] - LOAD[stockAt(state, b)]) ** 2;
      const [[swapped]] = images(state, a, b, 'exchange');
      budget.exchange += (amp * amp - amp * (wave.get(canonical(swapped))?.amp ?? 0)) / 2;
    }
  }
  return {bonds: bonds.length, ...Object.fromEntries(Object.entries(budget).map(([k, v]) => [k, fraction(v)]))};
}

// ---- light: the sender's echo off the far and the near contact -------------------------------------
const sub = (x, y) => rational(x.n * y.d - y.n * x.d, x.d * y.d), same = (x, y) => x.n === y.n && x.d === y.d;
const fieldOf = (state, extra = []) => new ElectricField(EDGES, FACES, [
  ...Object.entries(state.field).filter(([key, value]) => value && onChart.has(key)).map(([key, value]) => [...key.split(',').map(Number), rational(value)]),
  ...extra]);
const headStocks = (state, [a, b]) => new Map([[BigInt(a), stockAt(state, a)], [BigInt(b), stockAt(state, b)]]);
// `extra` adds a declared field word to all copies. `wait` holds the reply for whole field updates.
function echo(state, target, wait, extra = []) {
  const [blank, mark, off] = [0, 1, 2].map(() => fieldOf(state, extra));
  for (const field of [mark, off]) field.compare(kernel, 'exchange', headStocks(state, HEADS[0]), ...HEADS[0], 0);
  let hit = null, returned = null;
  const outward = [], back = [];
  for (let t = 0; t <= HORIZON; t++) {
    if (hit === null) outward.push(HEADS.map(head => showFraction(sub(mark.read(...head), blank.read(...head)))));
    if (hit === null && !same(mark.read(...HEADS[target]), blank.read(...HEADS[target]))) hit = t;
    if (hit !== null && t === hit + wait) mark.compare(kernel, 'exchange', headStocks(state, HEADS[target]), ...HEADS[target], 0);
    const signal = sub(mark.read(...HEADS[0]), off.read(...HEADS[0]));
    back.push(showFraction(signal));
    if (returned === null && signal.n) { returned = t; break; }
    for (const field of [blank, mark, off]) field.step();
  }
  return {hit, returned, first_return: back.at(-1), outward};
}
const lightOf = (state, wait = 0, extra = []) => ({far: echo(state, 2, wait, extra), near: echo(state, 1, wait, extra), near_held: echo(state, 1, wait + 1, extra)});
// The same launch at four charges on a prepared field: the response per unit of charge is one table.
function green(initial) {
  const table = [];
  for (const [j, head] of HEADS.entries()) for (const charge of [-3, -1, 1, 3]) {
    const blank = new ElectricField(EDGES, FACES, initial), mark = new ElectricField(EDGES, FACES, initial);
    for (let t = 0; t < 3; t++) for (const field of [blank, mark]) field.step();
    mark.write(...head, rational(mark.read(...head).n * 1n + BigInt(charge) * mark.read(...head).d, mark.read(...head).d));
    const rows = [];
    for (let t = 0; t <= DEPTH; t++) {
      rows.push(HEADS.map(h => { const d = sub(mark.read(...h), blank.read(...h)); return showFraction(rational(d.n, d.d * BigInt(charge))); }));
      for (const field of [blank, mark]) field.step();
    }
    table.push([j, charge, rows]);
  }
  return table;
}

// ---- hands: an exchange dwell on one bond, read by the witness and by a parity query ---------------
// The dwell generator on the two words of a bond is KAPPA * contrast^2 + (1 - S)/2 + d * (prepared word), with
// S the shipped exchange. d = 0 is the declared dwell, whose pi exposure is the booked full exchange.
const cmul = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c], cadd = ([a, b], [c, d]) => [a + c, b + d];
function dwell(wave, [a, b], theta, detuning = 0) {
  const result = new Map(), omega = Math.hypot(1, detuning), half = omega * theta / 2;
  const addTo = (state, amp) => { const key = canonical(state), old = result.get(key); result.set(key, {state, amp: old ? cadd(old.amp, amp) : amp}); };
  for (const {state, amp} of wave.values()) {
    const contrast = (LOAD[stockAt(state, a)] - LOAD[stockAt(state, b)]) ** 2, [[swapped]] = images(state, a, b, 'exchange');
    if (canonical(swapped) === canonical(state)) {
      const phase = -theta * (KAPPA * contrast + detuning);
      addTo(state, cmul(amp, [Math.cos(phase), Math.sin(phase)]));
      continue;
    }
    const phase = -theta * (KAPPA * contrast + (1 + detuning) / 2), common = [Math.cos(phase), Math.sin(phase)];
    addTo(state, cmul(amp, cmul(common, [Math.cos(half), -Math.sin(half) * detuning / omega])));
    addTo(swapped, cmul(amp, cmul(common, [0, Math.sin(half) / omega])));
  }
  return result;
}
const complexWave = wave => new Map([...wave].map(([key, {state, amp}]) => [key, {state, amp: [amp, 0]}]));
const round = x => Number(x.toFixed(12)) + 0;
function handVisit(wave, bond, theta, detuning = 0) {
  const after = dwell(complexWave(wave), bond, theta, detuning), stock = Array(7).fill(0);
  let overlap = 0, norm = 0;
  for (const {state, amp} of after.values()) {
    const weight = amp[0] ** 2 + amp[1] ** 2, [[swapped]] = images(state, ...bond, 'exchange'), other = after.get(canonical(swapped))?.amp ?? [0, 0];
    stock[stockAt(state, bond[0])] += weight;
    norm += weight;
    overlap += amp[0] * other[0] + amp[1] * other[1];
  }
  assert.ok(Math.abs(norm - 1) < 1e-12);
  // The witness reads its own stock, seven outcomes. A matched copy asks the odd-exchange parity of the bond.
  return {stock: stock.map(round), parity: {odd: round((1 - overlap) / 2), even: round((1 + overlap) / 2), refused: 0}};
}
const handsOf = (wave, rate = 1, detuning = 0) => HANDS.map(bond => ({bond, visits: VISITS.map(landmark =>
  ({landmark, ...handVisit(wave, bond, landmark * EXPOSURE * rate, detuning)}))}));

// ---- the material tag: a double launched toward the guard and compared with it ----------------------
// Readings are changes against the matched copy without the launch. The double replaces the colour stock
// of the launching owner with a balanced compensation that both arms and the unlaunched copy share.
function tagOf(state, hold = 0) {
  const guardStock = stockAt(state, GUARD), [launchTerm] = materialTerms(kernel, 'exchange', DOUBLE, stockAt(state, TAG.launch[1]));
  assert.deepEqual([launchTerm.left, launchTerm.right, launchTerm.changeThirds], [UPPER, DOUBLE, 3]);
  const withheld = materialTerms(kernel, 'repair', guardStock, stockAt(state, TAG.contact[1]));
  assert.ok(withheld.length === 1 && withheld[0].changeThirds === 0, 'the unlaunched contact is quiet');
  const currents = new Map();
  for (const term of materialTerms(kernel, 'repair', guardStock, launchTerm.right)) {
    currents.set(term.changeThirds, (currents.get(term.changeThirds) ?? 0) + (term.amplitudeHalves / 2) ** 2);
  }
  const branches = [...currents].sort((x, y) => x[0] - y[0]).map(([current, probability]) => {
    const field = new ElectricField(EDGES, FACES, [[...TAG.launch, rational(3)]]);
    let far = null, ports = null;
    for (let t = 0; t <= DEPTH; t++) {
      if (t === hold && current) field.write(...TAG.contact, rational(field.read(...TAG.contact).n + BigInt(current) * field.read(...TAG.contact).d, field.read(...TAG.contact).d));
      if (far === null && field.read(...HEADS[2]).n) far = [t, showFraction(field.read(...HEADS[2]))];
      if (ports === null && t === 1) ports = mouths.map(m => showFraction(field.read(...m)));
      field.step();
    }
    return {current, probability: fraction(probability), far_first: far[0], far_reading: far[1], sender_ports_at_1: ports};
  });
  const dark = new ElectricField(EDGES, FACES);
  for (let t = 0; t <= DEPTH; t++) { assert.ok(!dark.read(...HEADS[2]).n); dark.step(); }
  return branches;
}
const histogram = (branches, key, scale = 1) => {
  const table = {};
  for (const branch of branches) {
    const name = Array.isArray(branch[key]) ? branch[key].join(' ') : String(branch[key] * scale), [n, d = 1] = branch.probability.split('/').map(Number);
    table[name] = (table[name] ?? 0) + n / d;
  }
  return Object.fromEntries(Object.entries(table).sort());
};

// ---- acquire both arms of every birth orientation ---------------------------------------------------
const arms = {}, lightDigests = new Set();
let lightBranches = 0, unitLight = null;
for (const signs of ORIENTATIONS) {
  const reference = opening(signs, RESERVOIR), moved = moveVacancy(reference);
  for (const [arm, wave] of [['reference', reference], ['source', moved]]) {
    const transcripts = [...wave.values()].map(({state}) => lightOf(state)), tags = [...wave.values()].map(({state}) => tagOf(state));
    for (const transcript of transcripts) { lightDigests.add(JSON.stringify(transcript)); lightBranches++; }
    unitLight ??= transcripts[0];
    assert.equal(new Set(tags.map(t => JSON.stringify(t))).size, 1, 'the tag reads the guard, whose stock is sharp in an arm');
    const pairs = HANDS.map(([a, b]) => {
      const table = {};
      for (const {state, amp} of wave.values()) { const k = stockAt(state, a) + ',' + stockAt(state, b); table[k] = (table[k] ?? 0) + amp * amp; }
      return Object.fromEntries(Object.entries(table).sort().map(([k, v]) => [k, fraction(v)]));
    });
    const links = BIRTHS.map(([a, b]) => { const t = {}; for (const {state, amp} of wave.values()) { const f = state.field[seamKey(a, b)] ?? 0; t[f] = (t[f] ?? 0) + amp * amp; } return Object.fromEntries(Object.entries(t).sort().map(([k, v]) => [k, fraction(v)])); });
    // The same tag with the comparison at the guard booked one field update later.
    const held = [...wave.values()].map(({state}) => tagOf(state, 1));
    assert.equal(new Set(held.map(t => JSON.stringify(t))).size, 1);
    arms[signs + '|' + arm] = {wave, digest: waveDigest(wave), energy: energy(wave), pairs, links, hands: handsOf(wave), tag: tags[0], tagHeld: held[0]};
  }
  const fields = wave => [...wave.values()].map(({state, amp}) => JSON.stringify([JSON.parse(canonical(state)).slice(1), fraction(amp)])).sort();
  assert.deepEqual(fields(reference), fields(moved), 'the two arms hold the same field and collar records');
}
assert.equal(lightDigests.size, 1, 'the light transcript is one record for every branch of both arms');
assert.deepEqual([unitLight.far.hit, unitLight.far.returned, unitLight.near.hit, unitLight.near.returned, unitLight.near_held.returned], [3, 6, 6, 12, 13]);

// ---- two exact statements behind the readings -------------------------------------------------------
// (G) The shipped exchange is an involution on every pair of stocks at every link value, and it carries the
// charge difference of the two stocks. A dwell on (1 - S)/2 therefore has one Bohr frequency, 1, on unequal
// stocks and none on equal stocks, whatever the stocks and the link hold.
const exchangeTable = [];
for (let a = 0; a < 7; a++) for (let b = 0; b < 7; b++) {
  const [term] = materialTerms(kernel, 'exchange', a, b), [inverse] = materialTerms(kernel, 'exchange', term.left, term.right);
  assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.changeThirds], [b, a, 2, CHARGE[b] - CHARGE[a]]);
  assert.deepEqual([inverse.left, inverse.right, inverse.changeThirds], [a, b, 0 - term.changeThirds]);
  assert.equal(materialTerms(kernel, 'exchange', a, b).length, 1);
  exchangeTable.push([a, b, term.changeThirds, a === b ? 0 : 1]);
}
// (S) The face step is linear: the response of every contact to a launch, per unit of launched charge, is one
// table for every prepared field. Checked on seeded integer fields with their own face circulations.
let state32 = 0x27c0ffee;
const draw = () => { state32 = (Math.imul(state32, 1664525) + 1013904223) >>> 0; return state32; };
const greens = new Set(), FIELDS = 24;
greens.add(JSON.stringify(green([])));
for (let k = 0; k < FIELDS; k++) greens.add(JSON.stringify(green(EDGES.map(([a, b]) => [a, b, rational(draw() % 13 - 6)]))));
assert.equal(greens.size, 1, 'one response table for every prepared field');

// ---- an electric source on the light path: three thirds around a face through the guard ------------
const loopFace = FACES.find(face => sides(face).some(([a, b]) => seamKey(a, b) === seamKey(ROUTE[1], GUARD)));
const LOOP = sides(loopFace).map(([a, b]) => [a, b, 3]);
function withLoop(wave) {
  const result = new Map();
  for (const {state, amp} of wave.values()) {
    const field = {...state.field};
    for (const [a, b, value] of LOOP) field[seamKey(a, b)] = (field[seamKey(a, b)] ?? 0) + (a < b ? value : -value);
    put(result, {...state, field}, amp);
  }
  return result;
}
function absoluteFar(state) {
  const field = fieldOf(state), history = [];
  for (let t = 0; t <= HORIZON; t++) { history.push(field.read(...HEADS[2])); field.step(); }
  return history;
}

// ---- the load interferometer: the stencil in which the weighed load term reaches a phase ------------
// A probe vacancy replaces the upper single of the witness 1597173359, which changes no charge. A dwell of
// pi/3 on the seam to 1597173356, a dwell on the seam to the guard and the inverse first dwell follow.
function stencil(wave) {
  const [y, w] = TAG.launch, probe = new Map();
  for (const {state, amp} of wave.values()) put(probe, {...state, stocks: {...state.stocks, [w]: 0}}, amp);
  const start = complexWave(probe);
  return STENCIL.map(theta => {
    const end = dwell(dwell(dwell(start, [y, w], SPLIT), [w, GUARD], theta), [y, w], 2 * Math.PI - SPLIT);
    let back = 0;
    for (const [key, {amp}] of end) if (start.has(key)) back += amp[0] ** 2 + amp[1] ** 2;
    return round(back);
  });
}

// ---- comparisons: a reference record and a test record on matched copies ----------------------------
const scaleLight = (light, cadence) => Object.fromEntries(Object.entries(light).map(([name, {hit, returned, first_return}]) => {
  assert.ok(hit !== null && returned !== null, 'an echo did not return inside the horizon');
  return [name, {receiver_landmark: hit * cadence, return_landmark: returned * cadence, first_return}];
}));
const tagRecord = (branches, cadence = 1) => ({far_first_landmark: histogram(branches, 'far_first', cadence), sender_ports: histogram(branches, 'sender_ports_at_1')});
const first = wave => wave.values().next().value.state;
function recordOf(wave, {rate = 1, cadence = 1, wait = 0, detuning = 0} = {}) {
  return {hands: handsOf(wave, rate, detuning), light: scaleLight(lightOf(first(wave), wait), cadence), tag: tagRecord(tagOf(first(wave)), cadence)};
}
const comparisons = [];
for (const signs of ORIENTATIONS) {
  const reference = arms[signs + '|reference'].wave, moved = arms[signs + '|source'].wave;
  comparisons.push({kind: 'null', orientation: String(signs), reference: recordOf(reference), test: recordOf(reference)});
  comparisons.push({kind: 'source', orientation: String(signs), reference: recordOf(reference), test: recordOf(moved)});
}
const archived = arms[ARCHIVED + '|reference'].wave, looped = withLoop(archived);
const loopRecord = {hands: handsOf(looped), light: scaleLight(lightOf(first(looped)), 1), tag: tagRecord(tagOf(first(looped)))};
for (const {state} of looped.values()) assert.deepEqual(lightOf(state), unitLight);
const planted = [
  ['loop_source', loopRecord, {field: 'three thirds around the face of ' + loopFace.join(' ')}],
  ['planted_common', recordOf(archived, {rate: 1 / PLANTED.cadence, cadence: PLANTED.cadence}), {factor: 1 / PLANTED.cadence}],
  ['planted_hand_rate', recordOf(archived, {rate: 1 / PLANTED.cadence}), {factor: 1 / PLANTED.cadence}],
  ['planted_reply_wait', recordOf(archived, {wait: PLANTED.wait}), {wait: PLANTED.wait}],
  ['planted_detuning', recordOf(archived, {detuning: PLANTED.detuning}), {detuning: PLANTED.detuning}],
];
for (const [kind, test, setting] of planted) comparisons.push({kind, orientation: ARCHIVED, reference: recordOf(archived), test, setting});

// ---- receipts ---------------------------------------------------------------------------------------
const out = name => resolve(here, name), json = value => JSON.stringify(value, null, 1) + '\n';
const scoringPath = out('scoring.json');
// The salt is drawn once and kept, so that the record names and the order of the seeded draws stay fixed.
const salt = existsSync(scoringPath) ? JSON.parse(readFileSync(scoringPath)).salt : randomBytes(16).toString('hex');
const name = text => sha256(salt + '|' + text).slice(0, 16);
const loopChange = [...archived.values()].map(({state}, i) => {
  const a = absoluteFar(state), b = absoluteFar([...looped.values()][i].state);
  return a.reduce((worst, value, t) => { const d = sub(b[t], value), size = Number(d.n < 0n ? -d.n : d.n) / Number(d.d); return Math.max(worst, size); }, 0);
});
const sourceMap = {
  schema: 'oph.row27.common-retiming.source-map.v1',
  release: archive.release, manifests_sha256: archive.manifests_sha256,
  collider: {revision: COLLIDER, inputs_sha256: INPUTS},
  repository_inputs_sha256: RECORDS,
  region: {level: 202, seed: registeredSeeds.level202, centre: GUARD, radius: RADIUS, owners: region.owners,
    aperture_radius: apertureRadius, rim: RADIUS - apertureRadius,
    archived_owners_reproduced: archive.rows.length, archived_gateway_rows_reproduced: 3 * archive.rows.length},
  aperture: {faces: FACES, seams: EDGES.length, sender_ports: mouths},
  design: {guard: GUARD, reservoir: RESERVOIR, tour: TOUR, schedule: SCHEDULE, births: BIRTHS, charge_references: DONORS,
    signal_contacts: HEADS, hand_bonds: HANDS, tag: TAG, load_gain: KAPPA, visits_landmarks: VISITS, exposure_per_landmark: 'pi/24',
    horizon_updates: HORIZON, planted: PLANTED},
  arms: Object.fromEntries(Object.entries(arms).map(([key, {digest, energy, pairs, links, hands, tag, tagHeld}]) =>
    [key, {wave_sha256: digest, energy, pair_stocks: pairs, birth_link_values: links, hands, tag, tag_held_one_update: tagHeld}])),
  light: {branches_compared: lightBranches, distinct_transcripts: lightDigests.size, transcript: unitLight},
  exchange_involution: {pairs: exchangeTable.length, unequal_pairs: exchangeTable.filter(row => row[3]).length, table_sha256: sha256(JSON.stringify(exchangeTable))},
  superposition: {prepared_fields: FIELDS + 1, launches: 12, distinct_tables: greens.size, table_sha256: sha256([...greens][0])},
  electric_loop: {face: loopFace, seams: LOOP.length, branches: looped.size, light_transcripts_equal: true,
    birth_seams_on_the_loop: BIRTHS.filter(([a, b]) => LOOP.some(([x, y]) => seamKey(x, y) === seamKey(a, b))),
    energy_change: fraction([...looped.values()].reduce((sum, {state, amp}, i) => sum + amp * amp * (Object.values(state.field).reduce((s, v) => s + v * v / 2, 0)
      - Object.values([...archived.values()][i].state.field).reduce((s, v) => s + v * v / 2, 0)), 0)),
    largest_change_of_far_absolute_reading: round(Math.max(...loopChange)), least_change_of_far_absolute_reading: round(Math.min(...loopChange))},
  load_interferometer: {probe: 'vacancy at ' + TAG.launch[1], partner: TAG.launch[0], split: 'pi/3', dwell_over_pi: STENCIL.map(t => round(t / Math.PI)),
    return_probability: Object.fromEntries(ORIENTATIONS.flatMap(signs => ['reference', 'source'].map(arm => [signs + '|' + arm, stencil(arms[signs + '|' + arm].wave)])))},
};
const observations = {
  schema: 'oph.row27.common-retiming.observations.v1',
  booking: {exposure_per_landmark_at_reference_cadence: 'pi/24', calibration_landmark: 12, held_landmarks: [8, 15], prepared_landmark: 0,
    updates_per_landmark_at_reference_cadence: 1},
  allowance: 1e-9,
  comparisons: {}, records: {},
};
const key = {};
comparisons.forEach((comparison, index) => {
  const token = name('comparison|' + index), names = {reference: name(index + '|reference'), test: name(index + '|test')};
  observations.comparisons[token] = names;
  observations.records[names.reference] = comparison.reference;
  observations.records[names.test] = comparison.test;
  key[token] = {kind: comparison.kind, orientation: comparison.orientation, setting: comparison.setting ?? null};
});
const sorted = object => Object.fromEntries(Object.entries(object).sort(([a], [b]) => a < b ? -1 : 1));
observations.comparisons = sorted(observations.comparisons);
observations.records = sorted(observations.records);
const scoring = {schema: 'oph.row27.common-retiming.setting-key.v1', salt, comparisons: sorted(key)};
const files = {'source-map.json': json(sourceMap), 'observations.json': json(observations), 'scoring.json': json(scoring)};
for (const [file, text] of Object.entries(files)) {
  if (mode === '--write') writeFileSync(out(file), text);
  else assert.equal(readFileSync(out(file), 'utf8'), text, file + ' differs from the acquisition');
}
const meter = signs => [arms[signs + '|reference'].energy, arms[signs + '|source'].energy];
console.log(`${mode === '--write' ? 'Wrote' : 'Verified'} ${Object.keys(files).length} receipts: ${region.owners} owners replayed, ${archive.rows.length} archived owners reproduced, `
  + `${FACES.length} faces, ${lightBranches} branches with one light transcript, load meter ${meter('1,1').map(e => e.load).join(' to ')}, ${comparisons.length} comparisons.`);
