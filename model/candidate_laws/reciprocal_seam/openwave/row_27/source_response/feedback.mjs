// The decision is made on three pilot copies, before launching on fresh copies.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const job = JSON.parse(readFileSync(0, 'utf8'));
const root = resolve(process.argv[2], 'docs', 'LSS');
const js = resolve(root, 'electric-field.js');
const wasm = readFileSync(resolve(root, 'engine', 'lss.wasm'));
const sha = data => createHash('sha256').update(data).digest('hex');
// Git serves the reader with LF. Windows can check out its text with CRLF.
const interfaceSha = sha(readFileSync(js, 'utf8').replaceAll('\r\n', '\n'));
const wasmSha = sha(wasm);
assert.equal(interfaceSha, '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
assert.equal(wasmSha, 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const {ElectricField, rational, showFraction} = await import(pathToFileURL(js).href);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const step = rational(1, 3);
const stocks = new Map(job.stocks.map(([a, s]) => [BigInt(a), s]));
const loaded = job.flux.map(([a, b, v]) => [a, b, rational(v)]);
const add = (a, b) => rational(a.n*b.d + b.n*a.d, a.d*b.d);
const energy = e => rational(e.n*e.n, 2n*e.d*e.d);
const half = e => rational(e.n, 2n*e.d);
const negative = e => rational(-e.n, e.d);
const subtract = (a, b) => add(a, negative(b));

function tour(field, material, route, sign) {
  const [approach, rim] = route;
  const loop = sign > 0 ? rim.slice(1) : rim.slice(1).reverse();
  const path = [...approach, ...loop, rim[0], ...approach.slice(0, -1).reverse()];
  for (let k = 1; k < path.length; k++) {
    field.compare(kernel, 'exchange', material, path[k-1], path[k], 0);
  }
  assert.deepEqual(material, stocks);
}

function acquire(release, launch, faces, head, last) {
  const field = new ElectricField(job.edges, job.faces.slice(0, faces), loaded);
  const material = new Map(stocks);
  if (release) tour(field, material, job.right_route, 1);
  if (launch) tour(field, material, job.left_route, launch);
  const [owner, peer] = head;
  const trace = [];
  for (let k = 0; k <= last; k++) {
    const e = field.read(owner, peer);
    assert.deepEqual(field.read(peer, owner), negative(e));
    trace.push(e);
    if (k < last) field.step(step);
  }
  return trace;
}

function compareReturn(release, faces) {
  const tagged = acquire(release, 1, faces, job.home, 4);
  const blank = acquire(release, 0, faces, job.home, 4);
  return tagged.map((x, i) => subtract(x, blank[i]));
}

const sources = {};
const traces = {};
for (const [label, release] of [['ordinary', false], ['right_tour', true]]) {
  const pilot = [0, 1, -1].map(sign => acquire(release, sign, 3, job.sensor, 1)[1]);
  const [u0, plus, minus] = pilot.map(energy);
  const odd = half(subtract(plus, minus));
  const even = subtract(half(add(plus, minus)), u0);
  // Only the pilot's signed comparison is supplied to the controller.
  const chosen = odd.n < 0n ? 2 : 3;
  const selected = compareReturn(release, chosen);
  const full = compareReturn(release, 3);
  const parked = compareReturn(release, 2);
  assert.deepEqual(selected, chosen === 2 ? parked : full);
  traces[label] = {selected, full, parked};
  sources[label] = {
    pilot_E_blank_plus_minus: pilot.map(showFraction),
    pilot_U_blank_plus_minus: [u0, plus, minus].map(showFraction),
    odd: showFraction(odd), even: showFraction(even), selected_faces: chosen,
    selected_home_signed: selected.map(showFraction),
    forced_three_face_home_signed: full.map(showFraction),
    forced_two_face_home_signed: parked.map(showFraction),
  };
}
assert.deepEqual(traces.ordinary.full, traces.right_tour.full);
assert.deepEqual(traces.ordinary.parked, traces.right_tour.parked);
const contrast = traces.right_tour.selected.map((x, k) =>
  showFraction(subtract(x, traces.ordinary.selected[k])));
assert.deepEqual(contrast, ['0', '0', '0', '0', '1/2187']);
assert.deepEqual(Object.values(sources).map(s => [s.odd, s.even, s.selected_faces]),
  [['0', '1/18', 3], ['-2/9', '1/18', 2]]);
process.stdout.write(JSON.stringify({
  interface_sha256: interfaceSha, wasm_sha256: wasmSha, sources,
  selected_home_right_minus_ordinary: contrast,
}));
