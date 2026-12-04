import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {closeSync, openSync, readFileSync, readSync} from 'node:fs';
import {dirname, join} from 'node:path';
import {decodeCamera} from '../../../../../../large-defect-collider/docs/LSS/player-camera.js';
import {ElectricField, materialTerms, rational, showFraction} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const ldc = new URL('../../../../../../large-defect-collider/docs/LSS/', import.meta.url);
const cameraBytes = readFileSync(new URL('data/player-electric/face.json', ldc));
const wasm = readFileSync(new URL('engine/lss.wasm', ldc));
const register = JSON.parse(readFileSync(new URL('data/player-electric/manifest.json', ldc)));
const hash = bytes => createHash('sha256').update(bytes).digest('hex');
const packet = JSON.parse(cameraBytes);
assert.equal(packet.run, 'level202-r3000');
assert.equal(packet.release, '20261203-electric-seams-v1');
assert.equal(hash(cameraBytes), register.cameras.face.sha256);
assert.equal(packet.material_sha256, register.sources[packet.run].native_input_sha256['rows.u8']);
const archiveManifest = '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47';
const manifestArgument = process.argv.indexOf('--manifest');
if (manifestArgument >= 0) {
  const bytes = readFileSync(process.argv[manifestArgument + 1]);
  assert.equal(hash(bytes), archiveManifest);
  assert.equal(JSON.parse(bytes).files['level202-r3000/material/rows.u8'].sha256, packet.material_sha256);
}
const camera = decodeCamera(packet);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;

const face = [1597173462n, 1597173417n, 1597173422n, 1597173410n, 1597173457n, 1597173468n];
const donor = 1597173463n;
const rim = face.map((owner, i) => [owner, face[(i + 1) % face.length]]);
const edges = [...rim, [donor, face[0]], [donor, 1597173460n], [donor, 1597173461n], [1597173460n, 1597173416n]];
const owners = [...new Set(edges.flat())];
const pairs = [[face[0], donor], [face[1], face[2]]];
const sourceGateways = pairs.map(([a, b]) => camera.gateways.find(e => e.a === Number(a) && e.b === Number(b)));
assert.deepEqual(sourceGateways.map(g => [g.strict, g.rank]), [[true, 10], [true, 20]]);
for (const [a, b] of edges) {
  assert.ok(camera.gateways.some(g => g.rank !== null &&
    ((g.a === Number(a) && g.b === Number(b)) || (g.a === Number(b) && g.b === Number(a)))));
}
if (manifestArgument >= 0) {
  const dir = join(dirname(process.argv[manifestArgument + 1]), 'material');
  const records = new Map(packet.nodes.map(row => [BigInt(row[0]), row]));
  const formats = {'keys.u64': 8, 'rows.u8': 48, 'electric.i8': 8,
    'ports.u8': 3, 'neighbors.u32': 12, 'reverse.u8': 3, 'core-mask.u8': 1};
  const handles = new Map();
  const read = (file, row) => {
    const bytes = Buffer.alloc(formats[file]);
    assert.equal(readSync(handles.get(file), bytes, 0, bytes.length, row * bytes.length), bytes.length);
    return bytes;
  };
  try {
    for (const file of Object.keys(formats)) handles.set(file, openSync(join(dir, file), 'r'));
    for (const owner of owners) {
      const [, , index, ports, , reverse, words, , electric] = records.get(owner);
      assert.equal(read('keys.u64', index).readBigUInt64LE(), owner);
      assert.equal(read('core-mask.u8', index)[0], 1);
      assert.deepEqual([...read('ports.u8', index)], ports);
      assert.deepEqual([...read('reverse.u8', index)], reverse);
      assert.deepEqual([...read('rows.u8', index).subarray(4, 7)], words);
      assert.deepEqual([...new Int8Array(read('electric.i8', index))], electric);
    }
    for (const [from, to] of edges) for (const [a, b] of [[from, to], [to, from]]) {
      const [, , index, , peers, reverse, , ranks] = records.get(a);
      const [, , otherIndex, , otherPeers] = records.get(b);
      const s = peers.indexOf(Number(b));
      assert.ok(s >= 0);
      assert.equal(read('neighbors.u32', index).readUInt32LE(4 * s), otherIndex);
      assert.equal(reverse[s], otherPeers.indexOf(Number(a)));
      assert.equal(read('rows.u8', index).readUInt16LE(8 + 2 * s), ranks[s]);
    }
  } finally {
    for (const fd of handles.values()) closeSync(fd);
  }
}

const occupied = new Map(owners.map(owner => [owner, 1]));
for (const [a, b] of pairs) {
  occupied.set(a, 4);
  occupied.set(b, 5);
}
const charge = stock => BigInt(kernel.electric_charge_thirds(stock));

// Use a fixed tree to put the required outgoing divergence on the recorded chart.
const tree = new Map([[donor, null]]);
for (const parent of tree.keys()) {
  for (const [a, b] of edges) {
    const child = a === parent ? b : b === parent ? a : null;
    if (child !== null && !tree.has(child)) tree.set(child, parent);
  }
}
assert.equal(tree.size, owners.length);
const common = new ElectricField(edges, [face]);
const totals = new Map(owners.map(owner => [owner, charge(occupied.get(owner))]));
for (const [node, parent] of [...tree].reverse()) {
  if (parent === null) {
    assert.equal(totals.get(node), 0n);
    continue;
  }
  common.write(node, parent, rational(totals.get(node)));
  totals.set(parent, totals.get(parent) + totals.get(node));
}
function chargeCheck(field, stocks) {
  for (const owner of owners) {
    const value = field.enclosed([owner]);
    assert.equal(value.n, value.d * charge(stocks.get(owner)));
  }
}
function snapshot(field, stocks) {
  return {
    stockReadings: owners.map(owner => stocks.get(owner)),
    signedSeams: edges.map(([a, b]) => showFraction(field.read(a, b))),
    magnetic: showFraction(field.faces.values().next().value.magnetic),
  };
}
function run(bits, circulation = false) {
  const field = new ElectricField(edges, [face], edges.map(([a, b]) => [a, b, common.read(a, b)]));
  const stocks = new Map(occupied);
  const branches = pairs.map(([a, b], i) => {
    const left = bits[i] ? 6 : 0;
    const right = bits[i] ? 0 : 6;
    stocks.set(a, left);
    stocks.set(b, right);
    const terms = materialTerms(kernel, 'repair', left, right);
    const branch = terms.findIndex(t => t.left === 4 && t.right === 5 && t.coin === 0);
    assert.ok(branch >= 0);
    const term = terms[branch];
    assert.equal(term.amplitudeHalves, 1);
    const outgoing = field.read(a, b);
    field.write(a, b, rational(outgoing.n - BigInt(term.changeThirds) * outgoing.d, outgoing.d));
    return branch;
  });
  if (circulation) {
    for (const [a, b] of rim) {
      const flux = field.read(a, b);
      field.write(a, b, rational(flux.n + flux.d, flux.d));
    }
  }
  chargeCheck(field, stocks);
  const birth = pairs.map(([a, b], i) => field.compare(kernel, 'repair', stocks, a, b, branches[i]));
  const collars = birth.map(({term}) => term.collar);
  assert.deepEqual(collars, bits.map(bit => bit ? 2 : -2));
  chargeCheck(field, stocks);
  const atRelease = snapshot(field, stocks);
  for (const [a, b] of edges) {
    const {term, before} = field.compare(kernel, 'repair', stocks, a, b, 0);
    assert.deepEqual([term.left, term.right, term.changeThirds, term.amplitudeHalves, term.collar], [...before, 0, 2, null]);
  }
  field.step(rational(1, 3));
  chargeCheck(field, stocks);
  const next = snapshot(field, stocks);
  field.step(rational(1, 3), true);
  assert.deepEqual(snapshot(field, stocks), atRelease);
  return {collars, atRelease, next};
}
const words = [[0, 0], [0, 1], [1, 0], [1, 1]];
const measurements = words.map(bits => run(bits));
const reference = measurements[0];
for (const shot of measurements) {
  assert.deepEqual(shot.atRelease, reference.atRelease);
  assert.deepEqual(shot.next, reference.next);
}
const positive = run(words[0], true);
assert.equal(reference.next.magnetic, '-2');
assert.equal(positive.next.magnetic, '-4');

// Each arm has the same 1/16 herald. These exact declared preparation weights
// are therefore also the weights conditional on the two matched exits.
const independent = [4, 4, 4, 4];
const correlated = [6, 2, 2, 6];
const entropy = counts => -counts.reduce((sum, n) => sum + n / 16 * Math.log(n / 16), 0);
const menu = [1, 2, 4, 8, 16].map(denominator => {
  const fraction = 1 / denominator;
  const probabilities = correlated.map((n, i) => (independent[i] + fraction * (n - independent[i])) / 16);
  // Expected reference score derivative under the same signed law change.
  const forgotten = probabilities.reduce(
    (sum, p, i) => sum - Math.log(p) * fraction * (correlated[i] - independent[i]) / 16, 0);
  const retained = -fraction * Math.log(3) / 4;
  assert.ok(Math.abs(forgotten + fraction / 4 * Math.log((2 + fraction) / (2 - fraction))) < 1e-14);
  return {matchedFraction: '1/' + denominator, noFlagSlopeNats: +forgotten.toFixed(12),
    retainedFlagSlopeNats: +retained.toFixed(12), noFlagSlopeDividedByFractionSquared: +(forgotten / fraction ** 2).toFixed(12)};
});
const report = {
  release: packet.release,
  run: packet.run,
  runManifestSha256: archiveManifest,
  cameraSha256: hash(cameraBytes),
  wasmSha256: hash(wasm),
  sourceGateways: sourceGateways.map(({a, b, slot_a, slot_b, rank}) => ({a, b, slot_a, slot_b, rank})),
  ownerOffsetsInOrder: owners.map(Number),
  seamOffsetsInOrder: edges.map(edge => edge.map(Number)),
  twoExitHeraldProbability: '1/16 in every arm',
  words: measurements.map(shot => shot.collars),
  fairIndividualSigns: ['1/2', '1/2'],
  independent,
  correlated,
  entropyChangeNats: +(entropy(correlated) - entropy(independent)).toFixed(12),
  identicalReadingsAtRelease: reference.atRelease,
  identicalReadingsAfterOneFaceStep: reference.next,
  positiveControlMagneticContrastThirds: -2,
  modularReferenceContrast: menu,
};
const output = JSON.stringify(report, null, 2) + '\n';
if (process.argv.includes('--verify')) {
  assert.equal(output, readFileSync(new URL('two-collar-source.json', import.meta.url), 'utf8'));
  console.log('Verified four matched native exits, all late field controls and both modular reference readings.');
} else {
  process.stdout.write(output);
}
