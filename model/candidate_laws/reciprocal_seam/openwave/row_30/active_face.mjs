import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {decodeCamera} from '../../../../../../large-defect-collider/docs/LSS/player-camera.js';
import {materialTerms} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const collider = new URL('../../../../../../large-defect-collider/docs/LSS/', import.meta.url);
const data = new URL('data/player-electric/', collider);
const bytes = readFileSync(new URL('face.json', data));
const hash = buffer => createHash('sha256').update(buffer).digest('hex');
const manifest = JSON.parse(readFileSync(new URL('manifest.json', data)));
assert.equal(hash(bytes), manifest.cameras.face.sha256);
const packet = JSON.parse(bytes);
assert.equal(packet.run, 'level202-r3000');
const camera = decodeCamera(packet);
const wasm = readFileSync(new URL('engine/lss.wasm', collider));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const face = [1597173462, 1597173417, 1597173422, 1597173410, 1597173457, 1597173468];
const edges = face.map((station, i) => {
  const peer = face[(i + 1) % face.length];
  const entry = camera.gateways.find(g => Math.min(station, peer) === g.a && Math.max(station, peer) === g.b);
  assert.ok(entry && entry.rank !== null);
  return entry;
});

// The matrix is on *measured load outcomes*. Reduce all signed stock branches
// from the executable kernel before enumerating the load histories.
const load = stock => stock === 6 ? 2 : Number(stock !== 0);
const transitions = new Map();
for (let left = 0; left < 7; left++) for (let right = 0; right < 7; right++) {
  const pair = [load(left), load(right)];
  const terms = materialTerms(kernel, 'repair', left, right);
  assert.equal(terms.reduce((norm, term) => norm + term.amplitudeHalves ** 2, 0), 4);
  const strict = Math.abs(pair[0] - pair[1]) === 2;
  const output = strict ? [1, 1] : pair;
  for (const term of terms) {
    assert.deepEqual([load(term.left), load(term.right)], output);
    assert.equal(term.collar !== null, strict);
    if (!strict) assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.changeThirds],
      [left, right, 2, 0]);
  }
  transitions.set(pair.join(','), output);
}

function* orders(indices) {
  if (!indices.length) yield [];
  for (const edge of indices) for (const tail of orders(indices.filter(i => i !== edge))) yield [edge, ...tail];
}

function sweep(initial, order) {
  const reads = initial.slice();
  const births = [];
  for (const edge of order) {
    const next = (edge + 1) % reads.length;
    const incoming = [reads[edge], reads[next]];
    const outgoing = transitions.get(incoming.join(','));
    if (incoming.some((read, i) => read !== outgoing[i])) births.push(edge);
    [reads[edge], reads[next]] = outgoing;
  }
  return {reads, births};
}

const permutations = [...orders(face.map((_, i) => i))];
const inputCount = 3 ** face.length;
const census = {active: 0, quiet: 0, secondSweepChanged: 0, orderSensitivePreparations: 0,
  visitsByStrictCount: Array(1 + face.length / 2).fill(0)};
let illustrativePreparation;
for (let word = 0; word < inputCount; word++) {
  const input = face.map((_, i) => Math.floor(word / 3 ** i) % 3);
  const exits = new Map();
  for (const order of permutations) {
    const {reads, births} = sweep(input, order);
    census[births.length ? 'active' : 'quiet']++;
    census.visitsByStrictCount[births.length]++;
    const settled = sweep(reads, order.toReversed());
    if (settled.births.length) census.secondSweepChanged++;
    assert.deepEqual(settled.reads, reads);
    // Once quiet on every edge it is quiet for *any* subsequent order or subset.
    assert.ok(reads.every((value, i) => Math.abs(value - reads[(i + 1) % reads.length]) < 2));
    const key = reads.join(',');
    if (!exits.has(key)) exits.set(key, {order, reads, births});
  }
  if (exits.size > 1) {
    census.orderSensitivePreparations++;
    if (!illustrativePreparation && input.every(n => n === 0 || n === 2)) {
      illustrativePreparation = {input, exits: [...exits.values()].slice(0, 2)};
    }
  }
}

assert.equal(census.secondSweepChanged, 0);
assert.ok(census.active > 0 && census.visitsByStrictCount[3] > 0 && illustrativePreparation);
// Positive endpoint-reading control on exactly the same rim. An externally
// booked exchange moves a neutral single into a vacant home. Ordinary repair
// on this pair must report the original two readings.
const control = Object.fromEntries(['repair', 'exchange', 'withhold'].map(operation => {
  const [term] = materialTerms(kernel, operation, 4, 0);
  return [operation, {loads: [load(term.left), load(term.right)], transferThirds: term.changeThirds}];
}));
assert.deepEqual(control.exchange, {loads: [0, 1], transferThirds: 0});
assert.deepEqual(control.repair, {loads: [1, 0], transferThirds: 0});
const receipt = {run: packet.run, cameraSHA256: hash(bytes), kernelSHA256: hash(wasm), face,
  archivedRanks: edges.map(edge => edge.rank), stockPairsChecked: 49, inputCount,
  orders: permutations.length, census, illustrativePreparation, control};
if (process.argv.includes('--verify')) {
  assert.deepEqual(receipt, JSON.parse(readFileSync(new URL('active-face.json', import.meta.url))));
  console.log('Verified all ' + inputCount * permutations.length + ' preparations and complete orders on an enrolled Level 202 face.');
} else {
  console.log(JSON.stringify(receipt, null, 2));
}
