// Run with Node from the RER checkout. Pass --ldc PATH for another Collider checkout.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options: {ldc: {type: 'string'}, write: {type: 'boolean'}}});
const local = name => new URL(name, import.meta.url);
const ldc = resolve(values.ldc ?? fileURLToPath(local('../../../../../../../large-defect-collider/')));
const docs = name => resolve(ldc, 'docs/LSS', name);
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const loadPinned = (path, digest) => {
  const bytes = readFileSync(path);
  assert.equal(sha(bytes), digest, path);
  return bytes;
};
const pins = {
  witness: '117c48aaac7bbd20854e5a93f128ac964b126b829e46bb2798e496226f366311',
  wasm: '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916',
  electric_reader: '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6',
};
const rim = JSON.parse(loadPinned(docs('data/excitations/level202-r7904-quark-rims.json'), pins.witness));
const manifest = 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac';
assert.deepEqual([rim.run, rim.release, rim.native_manifest_sha256], ['level202-r7904', '20261203-electric-seams-v1', manifest]);
const face = rim.representative;
assert.equal(face.component_id, 79044077650042);
const {lower, upper} = face.paths;
assert.deepEqual([lower.rows, upper.rows, lower.charges_thirds, upper.charges_thirds],
  [[40, 228, 248], [52, 20, 200], [-3, 1, 1], [0, 1, 1]]);
const participants = [228, 248, 200, 20];
const homes = participants.map(row => face.stations.find(home => home.row === row));
for (const home of homes) {
  assert.deepEqual([home.initial_load, home.settled_load, home.payload, home.initial_charge_thirds, home.settled_charge_thirds], [1,1,1,1,1]);
}
const gateways = participants.slice(1).map((row, i) => {
  const edge = face.oriented_rim.find(e => e.first_row === participants[i] && e.second_row === row);
  assert.deepEqual([edge.first_receipt, edge.second_receipt, edge.first_primary_thirds, edge.second_primary_thirds], [5,5,0,0]);
  return edge;
});
const wasm = loadPinned(docs('engine/lss.wasm'), pins.wasm);
loadPinned(docs('electric-field.js'), pins.electric_reader);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {materialTerms} = await import(pathToFileURL(docs('electric-field.js')));
const colours = [1, 2, 3];
const words = colours.flatMap(a => colours.flatMap(b => colours.flatMap(c => colours.map(d => [a,b,c,d]))));
const index = w => w.reduce((n, colour) => 3*n + colour - 1, 0);
for (const a of colours) for (const b of colours) {
  const quiet = materialTerms(kernel, 'repair', a, b);
  assert.deepEqual(quiet, [{left:a, right:b, amplitudeHalves:2, coin:null, collar:null, changeThirds:0}]);
}
const exchange = gateways.map((_, bond) => words.map(w => {
  const terms = materialTerms(kernel, 'exchange', w[bond], w[bond + 1]);
  assert.equal(terms.length, 1);
  const [t] = terms;
  assert.deepEqual([t.amplitudeHalves, t.collar, t.changeThirds], [2, null, 0]);
  const out = [...w];
  out.splice(bond, 2, t.left, t.right);
  return index(out);
}));
// The commissioned route flag is prepared and read in equal superpositions.
// A route of odd length receives a minus sign. The accepted amplitude is sum/6.
const routes = [[], [0], [1], [0,1], [1,0], [0,1,0]];
function project(ket, start) {
  const out = new Int32Array(words.length);
  for (const route of routes) {
    const sign = route.length % 2 ? -1 : 1;
    for (let i = 0; i < ket.length; i++) {
      const target = route.reduce((j, edge) => exchange[start + edge][j], i);
      out[target] += sign * ket[i];
    }
  }
  return out; // Six times the projected ket. Norm ratios below restore the factor.
}
function basis(word) {
  const ket = new Int32Array(words.length);
  ket[index(word)] = 1;
  return ket;
}
const mixed = words.map(basis);
function pairControl(sign) {
  return colours.flatMap(c => colours.map(d => {
    const ket = basis([1,2,c,d]);
    ket[index([2,1,c,d])] = sign;
    return ket;
  }));
}
const weight = ensemble => ensemble.reduce((total, ket) => total + ket.reduce((n,x) => n + x*x, 0), 0);
const gcd = (a,b) => b === 0 ? a : gcd(b, a % b);
function sample(name, offered, numerator, denominator) {
  const bytes = createHash('shake256', {outputLength: 4*offered}).update('oph.rim.singlet.v1/' + name).digest();
  let count = 0;
  for (let i = 0; i < offered; i++) {
    if (bytes.readUInt32LE(4*i) * denominator < numerator * 2**32) count++;
  }
  return count;
}
const banks = [
  ['left_then_neighbour', mixed, [0,0,1,0]],
  ['right_fresh', mixed, [1]],
  ['left_antisymmetric_pair', pairControl(-1), [0]],
  ['left_symmetric_pair', pairControl(1), [0]],
];
const family = banks.reduce((n, bank) => n + bank[2].length, 0);
const trials = 262144;
const readings = {};
for (const [bank, source, starts] of banks) {
  let ensemble = source, offered = trials;
  readings[bank] = starts.map((start, stage) => {
    assert.ok(offered > 0);
    const before = weight(ensemble);
    ensemble = ensemble.map(ket => project(ket, start));
    const after = weight(ensemble), div = gcd(after, 36*before);
    const numerator = after/div, denominator = 36*before/div;
    const accepted = sample(`${bank}/${stage}`, offered, numerator, denominator);
    // Hoeffding and a union bound over every bank and stage; include 32-bit sampling granularity.
    const radius = Math.sqrt(Math.log(2*family/0.01)/(2*offered)) + 2**-32;
    const p = accepted/offered;
    const record = {flag_owner_row: participants[start + 1], triple: participants.slice(start,start+3),
      offered, accepted, refused: offered-accepted, forecast: `${numerator}/${denominator}`,
      simultaneous_99: [Math.max(0,p-radius), Math.min(1,p+radius)]};
    offered = accepted;
    return record;
  });
}
const result = {release:rim.release, run:rim.run, manifest_sha256:manifest, inputs_sha256:pins,
  protocol_sha256:sha(readFileSync(local('PROTOCOL.md'))), component:face.component_id, face:face.face_id,
  homes, gateways, lower, upper, trials_per_bank:trials, simultaneous_stages:family,
  preparation:'Fresh copies of the four retained +e/3 singles, conditional on charge with independent private references unread. Control pairs are prepared coherently. All flag readings are simulated.',
  readings};
const bytes = JSON.stringify(result, null, 2) + '\n';
if (values.write) writeFileSync(local('readings.json'), bytes);
else assert.equal(bytes, readFileSync(local('readings.json'), 'utf8'), 'Deposited replay differs');
for (const [name, stages] of Object.entries(readings)) console.log(name, stages.map(r => `${r.accepted}/${r.offered} (${r.forecast})`).join(', '));
