import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {closeSync, openSync, readFileSync, readSync} from 'node:fs';
import {join} from 'node:path';
import {decodeCamera} from '../../../../../../large-defect-collider/docs/LSS/player-camera.js';
import {ElectricField, materialTerms, rational as q, showFraction as show} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const ldc = new URL('../../../../../../large-defect-collider/docs/LSS/', import.meta.url);
const bytes = path => readFileSync(new URL(path, ldc));
const packetBytes = bytes('data/player-electric/face.json');
const packet = JSON.parse(packetBytes);
const registered = JSON.parse(bytes('data/player-electric/manifest.json'));
const wasm = bytes('engine/lss.wasm');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
assert.equal(packet.release, '20261203-electric-seams-v1');
assert.equal(packet.run, 'level202-r3000');
assert.equal(sha(packetBytes), registered.cameras.face.sha256);
assert.equal(packet.material_sha256, registered.sources[packet.run].native_input_sha256['rows.u8']);
const manifestSha = '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47';

// One six-gateway elementary face, chosen before the replays. Both births
// drive the same oriented circulation. Four side links carry compensating
// charge. Everything outside this commissioned circuit is held.
const face = [1597173373n, 1597173375n, 1597173374n, 1597173369n, 1597173371n, 1597173370n];
const rim = face.map((a, i) => [a, face[(i + 1) % face.length]]);
const edges = [...rim, [face[0], 1597173365n], [face[1], 1597173372n],
  [face[2], 1597173362n], [face[3], 1597173322n]];
const owners = [...new Set(edges.flat())];
const births = [rim[0], rim[2]];
const pickup = rim[1];
const camera = decodeCamera(packet);
const nodes = new Map(packet.nodes.map(row => [BigInt(row[0]), row]));
const gate = (a, b) => camera.gateways.find(g =>
  g.a === Number(a < b ? a : b) && g.b === Number(a < b ? b : a));
assert.deepEqual(births.map(edge => [gate(...edge)?.strict, gate(...edge)?.rank]), [[true, 2], [true, 5]]);
assert.equal(gate(...pickup).rank, 3);
for (const [a, b] of edges) assert.ok(gate(a, b));
for (const [i, [a, b]] of rim.entries()) {
  const row = nodes.get(a), slot = row[4].indexOf(Number(b));
  assert.equal(nodes.get(b)[4][(row[5][slot] + 1) % 3], Number(face[(i + 2) % face.length]));
}
const archive = process.env.OPH_ELECTRIC_ARCHIVE;
if (archive) {
  const base = join(archive, packet.run);
  const manifest = readFileSync(join(base, 'manifest.json'));
  assert.equal(sha(manifest), manifestSha);
  assert.equal(JSON.parse(manifest).files[packet.run + '/material/rows.u8'].sha256, packet.material_sha256);
  const sizes = {'keys.u64': 8, 'rows.u8': 48, 'ports.u8': 3,
    'reverse.u8': 3, 'neighbors.u32': 12, 'electric.i8': 8, 'core-mask.u8': 1};
  const fds = {};
  try {
    for (const f of Object.keys(sizes)) fds[f] = openSync(join(base, 'material', f), 'r');
    const read = (file, owner) => {
      const row = nodes.get(owner)[2], out = Buffer.alloc(sizes[file]);
      assert.equal(readSync(fds[file], out, 0, out.length, row * out.length), out.length);
      return out;
    };
    for (const owner of owners) {
      const [,, , ports, , reverse, words, , electric] = nodes.get(owner);
      assert.equal(read('keys.u64', owner).readBigUInt64LE(), owner);
      assert.equal(read('core-mask.u8', owner)[0], 1);
      assert.deepEqual([...read('ports.u8', owner)], ports);
      assert.deepEqual([...read('reverse.u8', owner)], reverse);
      assert.deepEqual([...read('rows.u8', owner).subarray(4, 7)], words);
      assert.deepEqual([...new Int8Array(read('electric.i8', owner))], electric);
    }
    for (const edge of edges) for (const [a, b] of [edge, edge.toReversed()]) {
      const s = nodes.get(a)[4].indexOf(Number(b));
      assert.equal(read('neighbors.u32', a).readUInt32LE(4*s), nodes.get(b)[2]);
      assert.equal(read('rows.u8', a).readUInt16LE(8 + 2*s), nodes.get(a)[7][s]);
    }
  } finally {
    for (const fd of Object.values(fds)) closeSync(fd);
  }
}

const add = (a,b) => q(a.n*b.d+b.n*a.d,a.d*b.d);
const neg = a => q(-a.n,a.d);
const sub = (a,b) => add(a,neg(b));
const mul = (a,b) => q(a.n*b.n,a.d*b.d);
const square = a => mul(a,a);
const sum = list => list.reduce(add,q(0));
const equal = (a,b) => assert.equal(show(a),show(b));
const h = q(1,3);
const charge = stock => BigInt(kernel.electric_charge_thirds(stock));
const curl = field => sum(rim.map(edge => field.read(...edge)));
const magnetic = field => field.faces.values().next().value.magnetic;
const electric = field => mul(q(1,2),sum(edges.map(edge => square(field.read(...edge)))));
const budget = field => add(electric(field),mul(q(1,2),mul(magnetic(field),sub(magnetic(field),mul(h,curl(field))))));
const material = stocks => owners.map(owner => stocks.get(owner));
const snapshot = (field, stocks) => ({
  stocks: material(stocks),
  signedSeams: edges.map(edge => show(field.read(...edge))),
  curl: show(curl(field)),
  magnetic: show(magnetic(field)),
  fieldBudget: show(budget(field)),
});
function checkCharge(field, stocks) {
  for (const observer of owners) equal(field.enclosed([observer]), q(charge(stocks.get(observer))));
}
function staticField(stocks) {
  // First solve divergence on a tree. Then remove the entire circulating
  // component to get the unique minimum-norm field for these charges.
  const treeEdges = edges.slice(1);
  const parent = new Map([[face[0], null]]);
  for (const node of parent.keys()) for (const [a, b] of treeEdges) {
    const other = node === a ? b : node === b ? a : null;
    if (other !== null && !parent.has(other)) parent.set(other, node);
  }
  assert.equal(parent.size, owners.length);
  const field = new ElectricField(edges, [face]);
  const totals = new Map(owners.map(o => [o, charge(stocks.get(o))]));
  for (const [a, b] of [...parent].reverse()) if (b !== null) {
    field.write(a,b,q(totals.get(a)));
    totals.set(b,totals.get(b) + totals.get(a));
  } else assert.equal(totals.get(a), 0n);
  const circulation = mul(q(1,6),curl(field));
  for (const [a,b] of rim) field.write(a,b,sub(field.read(a,b),circulation));
  equal(curl(field), q(0));
  checkCharge(field, stocks);
  return field;
}
const exitStocks = new Map(owners.map(o => [o, 1]));
for (const [a,b] of births) { exitStocks.set(a,4); exitStocks.set(b,5); }
const baseline = staticField(exitStocks);
const baseEnergy = electric(baseline);

function workStroke(field, stocks) {
  const before = snapshot(field, stocks);
  const e = field.read(...pickup);
  const {outward, term} = field.compare(kernel, 'exchange', stocks, ...pickup, 0);
  const work = mul(q(1,2),sub(square(outward),square(e)));
  equal(q(term.changeThirds), q(3));
  checkCharge(field, stocks);
  field.compare(kernel, 'exchange', stocks, ...pickup, 0);
  assert.deepEqual(snapshot(field, stocks),before);
  return work;
}
const baseWork = workStroke(baseline,exitStocks);
function run(word, coin) {
  const stocks = new Map(exitStocks);
  births.forEach(([a,b],i) => {stocks.set(a,word[i] ? 6 : 0); stocks.set(b,word[i] ? 0 : 6);});
  const field = staticField(stocks);
  const initial = snapshot(field,stocks);
  const e0 = electric(field);
  const records = births.map(([a,b],i) => {
    const branch = materialTerms(kernel,'repair',stocks.get(a),stocks.get(b)).findIndex(
      term => term.left === 4 && term.right === 5 && term.coin === coin[i]);
    assert.ok(branch >= 0);
    const before = electric(field);
    const {term, prior, outward, peer} = field.compare(kernel,'repair',stocks,a,b,branch);
    const work = mul(q(1,2),sub(square(outward),square(prior)));
    equal(work, sub(electric(field),before));
    equal(peer,neg(outward));
    assert.equal(term.collar,word[i] ? 2 : -2);
    assert.equal(term.amplitudeHalves,1);
    checkCharge(field, stocks);
    return {coin:term.coin, collar:term.collar, currentThirds:term.changeThirds,
      prior:show(prior), outward:show(outward), peer:show(peer), work:show(work), value:work};
  });
  assert.deepEqual(material(stocks),material(exitStocks));
  const release = snapshot(field,stocks);
  const stored = sub(electric(field),baseEnergy);
  const repairWork = sum(records.map(r => r.value));
  equal(repairWork, sub(electric(field),e0));
  equal(electric(field),budget(field));
  const energy = budget(field);
  field.step(h);
  checkCharge(field,stocks);
  equal(budget(field),energy);
  const read = snapshot(field,stocks);
  const pickupWork = workStroke(field,stocks);
  field.step(h,true);
  assert.deepEqual(snapshot(field,stocks),release);
  return {word, initial, records:records.map(({value,...r}) => r), release, afterOneFieldUpdate:read,
    pickupWork:show(pickupWork), stored, repairWork, e0};
}
const words = [[0,0],[0,1],[1,0],[1,1]];
const shots = words.map(word => {
  const ref = run(word,[0,0]);
  for (const coins of words.slice(1)) {
    const alternative = run(word,coins);
    assert.deepEqual(alternative.release,ref.release);
    assert.deepEqual(alternative.afterOneFieldUpdate,ref.afterOneFieldUpdate);
    assert.equal(alternative.pickupWork,ref.pickupWork);
  }
  return ref;
});
const [quiet,singleB,singleA,held] = shots;
// No two-birth fit: form the predicted held read from the two one-birth arms.
const fromString = s => q(...s.split('/').map(BigInt));
const predictedRim = quiet.release.signedSeams.map((e,i) =>
  show(sub(add(fromString(singleA.release.signedSeams[i]),fromString(singleB.release.signedSeams[i])),fromString(e))));
assert.deepEqual(held.release.signedSeams,predictedRim);
const predictedStored = sub(mul(q(1,2),sum(predictedRim.map(e=>square(fromString(e))))),baseEnergy);
equal(held.stored,predictedStored);
const heldMagnetic = sub(add(fromString(singleA.afterOneFieldUpdate.magnetic),
  fromString(singleB.afterOneFieldUpdate.magnetic)),fromString(quiet.afterOneFieldUpdate.magnetic));
equal(fromString(held.afterOneFieldUpdate.magnetic),heldMagnetic);
const heldWork = sub(add(fromString(singleA.pickupWork),fromString(singleB.pickupWork)),baseWork);
equal(fromString(held.pickupWork),heldWork);
const weighted = (ws, xs) => sum(xs.map((v,i) => mul(q(ws[i],16),v)));
const meanDifference = (n, xs) => sub(weighted(n,xs),weighted([4,4,4,4],xs));
const contrasts = Object.fromEntries([
  ['moreAgreement',[6,2,2,6]],['lessAgreement',[2,6,6,2]],
].map(([name,w]) => [name,{weightsOutOf16:w,
  staticIncomingStorage:show(meanDifference(w,shots.map(s => s.e0))),
  twoNativeRepairPayments:show(meanDifference(w,shots.map(s => s.repairWork))),
  releasedFieldStorage:show(meanDifference(w,shots.map(s => s.stored))),
  signedPickupWork:show(meanDifference(w,shots.map(s => fromString(s.pickupWork)))),
  afterAccountingForMeasuredIncomingStorageAndElectricalPayments:show(meanDifference(w,
    shots.map(s => sub(add(baseEnergy,s.stored),add(s.e0,s.repairWork))))),
}]));
assert.deepEqual(Object.values(contrasts.moreAgreement).slice(1),['-3/16','3/8','3/16','0','0']);
assert.deepEqual(Object.values(contrasts.lessAgreement).slice(1),['3/16','-3/8','-3/16','0','0']);
const result = {
  release:packet.release, run:packet.run, archiveManifestSha256:manifestSha,
  cameraSha256:sha(packetBytes), wasmSha256:sha(wasm),
  ownersInOrder:owners.map(Number), seamsInOrder:edges.map(e=>e.map(Number)),
  nativeBirthRanks:[2,5], pickupSeam:pickup.map(Number), nativePickupRank:3,
  arbitraryCommissionedUpdate:'1/3, not a proper duration',
  energyUnit:'square of charge-third; no physical energy gain assumed',
  exitHeraldProbability:'1/4 per shot in any arm, retaining both coin values on each selected material exit',
  staticExitReference:snapshot(baseline,exitStocks), referencePickupWork:show(baseWork),
  held11FromSingleCurrentShots:{signedSeams:predictedRim, excessStorage:show(predictedStored),
    nextMagnetic:show(heldMagnetic), nextPickupWork:show(heldWork)},
  contrasts,
  shots:shots.map(({stored,repairWork,e0,...s})=>({...s,circulatingStorage:show(stored),repairWork:show(repairWork)})),
};
const rendered = JSON.stringify(result,null,2) + '\n';
if (process.argv.includes('--verify')) {
  assert.equal(rendered, readFileSync(new URL('cofacial-work.json',import.meta.url),'utf8'));
  console.log('Verified cofacial source, signed reversible work, held double-birth read and exact electrical subtraction.');
} else process.stdout.write(rendered);
