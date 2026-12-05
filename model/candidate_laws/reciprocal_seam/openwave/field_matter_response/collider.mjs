// Replay the sharp histories in the pinned Collider, then apply the ideal reference reader.
import assert from 'node:assert/strict';
import {execFile} from 'node:child_process';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {parseArgs, promisify} from 'node:util';
import {pathToFileURL} from 'node:url';

const {values: args} = parseArgs({options: {
  'ldc-root': {type: 'string'}, verify: {type: 'boolean'}, record: {type: 'boolean'},
}});
if (!args['ldc-root'] || Boolean(args.verify) === Boolean(args.record)) {
  throw new Error('Use --ldc-root PATH and exactly one of --verify or --record (writes to stdout).');
}
const protocolBytes = readFileSync(new URL('protocol.json', import.meta.url));
const protocol = JSON.parse(protocolBytes);
const {geometry, preparation, panels, sources} = protocol;
const root = resolve(args['ldc-root']);
const deck = pathToFileURL(resolve(root, 'docs/LSS') + '/');
const read = name => readFileSync(new URL(name, deck));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const {stdout: revision} = await promisify(execFile)('git', ['-C', root, 'rev-parse', 'HEAD']);
assert.equal(revision.trim(), sources.collider_main);
const wasm = read('engine/lss.wasm');
assert.equal(sha(wasm), sources.wasm_sha256);
assert.equal(sha(read('electric-field.js')), sources.field_sha256);
assert.equal(sha(read('sphere-frame.js')), sources.frame_sha256);
const moduleReceipt = JSON.parse(read('engine/module.json'));
assert.equal(moduleReceipt.sha256, sources.wasm_sha256);
assert.equal(moduleReceipt.electric_pin, sources.electric_pin);
const {sphereFrame} = await import(new URL('sphere-frame.js', deck));
const {ElectricField, materialTerms, rational, showFraction} =
  await import(new URL('electric-field.js', deck));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
assert.equal(kernel.electric_abi_version(), 1);
assert.deepEqual(sphereFrame.faces, geometry.oriented_faces);

const faces = geometry.oriented_faces;
const cycleEdges = cycle => cycle.slice(1).map((b, i) => [cycle[i], b]);
const edges = [...new Set(faces.flatMap(face => cycleEdges([...face, face[0]]))
  .map(([a, b]) => Math.min(a, b) * 12 + Math.max(a, b)))]
  .sort((a, b) => a - b).map(key => [Math.floor(key / 12), key % 12]);
assert.equal(edges.length, 30);
const route = cycleEdges(geometry.route);
const reverse = cycleEdges([...geometry.route].reverse());
const [hn, hd] = protocol.evolution.h.split('/');
const h = rational(hn, hd);
const add = (a, b) => rational(a.n * b.d + b.n * a.d, a.d * b.d);
const format = (n, d) => showFraction(rational(n, d));

const fieldWords = new Map(), usedTerms = new Map();
const vector = field => [
  ...edges.map(([a, b]) => field.read(a, b)),
  ...Array.from(field.faces.values(), face => face.magnetic),
];
function snapshot(field, stock) {
  for (const [port, value] of stock) {
    assert.equal(showFraction(field.enclosed([port])), String(kernel.electric_charge_thirds(value)));
  }
  const key = vector(field).map(showFraction).join(' ');
  if (!fieldWords.has(key)) fieldWords.set(key, fieldWords.size);
  return fieldWords.get(key);
}

function opening(sign) {
  const field = new ElectricField(edges, faces, preparation.base_electric_thirds
    .map(([a, b, q]) => [a, b, rational(q)]));
  for (const [a, b] of route) field.write(a, b, add(field.read(a, b), rational(sign)));
  const [first, second] = field.faces.values();
  first.magnetic = rational(sign);
  second.magnetic = rational(-sign);
  const stock = new Map(geometry.ports.map(port => [BigInt(port), preparation.stocks[port]]));
  return {field, stock};
}

const termRow = t => [t.left, t.right, t.amplitudeHalves, t.coin, t.collar, t.changeThirds];
function compare(field, stock, op, [a, b], branch = 0) {
  const {before, term, outward, peer, prior} = field.compare(kernel, op, stock, a, b, branch);
  const key = [op, ...before].join('/');
  if (!usedTerms.has(key)) usedTerms.set(key, materialTerms(kernel, op, ...before).map(termRow));
  assert.deepEqual(termRow(term), usedTerms.get(key)[branch]);
  assert.deepEqual(add(prior, rational(term.changeThirds)), outward);
  assert.deepEqual(peer, rational(-outward.n, outward.d));
  return term;
}

function history(sign, branch, panel, takeRoute) {
  const {field, stock} = opening(sign);
  const stages = [snapshot(field, stock)];
  const birth = compare(field, stock, 'repair', geometry.repair, branch);
  stages.push(snapshot(field, stock));
  const touch = edge => {
    const term = compare(field, stock, takeRoute ? 'exchange' : 'withhold', edge);
    assert.deepEqual([term.amplitudeHalves, term.coin, term.collar], [2, null, null]);
    stages.push(snapshot(field, stock));
  };
  touch(route[0]);
  field.step(h);
  stages.push(snapshot(field, stock));
  if (panel.inverse_step) {
    field.step(h, true);
    stages.push(snapshot(field, stock));
    assert.equal(stages.at(-1), stages.at(-3));
  }
  route.slice(1).forEach(touch);
  if (panel.reverse_route) reverse.forEach(touch);
  return {stages, stocks: [...stock.values()], birth: termRow(birth),
    sharp_weight: format(birth.amplitudeHalves ** 2, 4)};
}

function routePhase(setting, openingMagnetic) {
  if (setting === 'one') return [1, 0];
  if (setting === 'i') return [0, 1];
  assert.equal(setting, 'i^B0');
  // Supplied phase gate on a sharp input, evaluated before the reference read.
  const gate = {'0': [1, 0], '1': [0, 1], '-1': [0, -1]};
  assert(Object.hasOwn(gate, openingMagnetic));
  return gate[openingMagnetic];
}

function readPanel(paths, phase, copied) {
  const outside_birth = {X: ['0', '0'], Y: ['0', '0']};
  const rows = paths.map(([bypass, routed]) => {
    assert.deepEqual(bypass.stocks, routed.stocks);
    assert.deepEqual(bypass.birth, routed.birth);
    const [,, a, coin, collar] = bypass.birth;
    const visible = !copied && bypass.stages.at(-1) === routed.stages.at(-1);
    const [re, im] = visible ? phase.map(q => q * a * a) : [0, 0];
    const probabilities = cross => [format(a * a + cross, 8), format(a * a - cross, 8)];
    return {coin, collar, stocks: bypass.stocks, reference_times_8: [a * a, a * a, re, im],
      X: probabilities(re), Y: probabilities(im)};
  });
  const stockLabels = rows.map(({coin, collar, stocks}) => JSON.stringify([coin, collar, stocks]));
  assert.equal(new Set(stockLabels).size, rows.length, 'Births require joint coherent reduction');
  return {rows, outside_birth};
}

const profiles = Object.fromEntries(['split', 'bare_loop', 'matched'].map(name =>
  [name, panels[name]]));
const arms = Object.fromEntries(Object.entries(preparation.backgrounds).map(([name, sign]) => {
  const {field, stock} = opening(sign);
  const initial = snapshot(field, stock);
  const electric = showFraction(field.read(...route[0]));
  const magnetic = showFraction(field.faces.values().next().value.magnetic);
  const histories = Object.fromEntries(Object.entries(profiles).map(([key, profile]) =>
    [key, Array.from({length: 4}, (_, branch) =>
      [false, true].map(path => history(sign, branch, profile, path)))]));
  const readings = Object.fromEntries(Object.entries(panels).map(([key, panel]) => {
    const profile = Object.keys(profiles).find(name =>
      profiles[name].inverse_step === panel.inverse_step
      && profiles[name].reverse_route === panel.reverse_route);
    return [key, readPanel(histories[profile], routePhase(panel.phase, magnetic), panel.copy)];
  }));
  return [name, {initial, diagnostics: {electric, magnetic}, histories, readings}];
}));

const header = {schema: protocol.schema, protocol_sha256: sha(protocolBytes), sources, edges};
const entry = ([key, value]) => '  ' + JSON.stringify(key) + ': ' + JSON.stringify(value);
function section(key, entries, indent = '  ') {
  return indent + JSON.stringify(key) + ': {\n' + entries.map(s => '  ' + s).join(',\n') + '\n' + indent + '}';
}
const report = '{\n' + [
  ...Object.entries(header).map(entry),
  '  "fields": [\n' + [...fieldWords.keys()].map(word => '    ' + JSON.stringify(word)).join(',\n') + '\n  ]',
  section('terms', [...usedTerms.entries()].sort().map(entry)),
  section('arms', Object.entries(arms).map(([name, arm]) => section(name, [
    ...Object.entries({initial: arm.initial, diagnostics: arm.diagnostics}).map(entry),
    section('histories', Object.entries(arm.histories).map(entry)),
    section('readings', Object.entries(arm.readings).map(entry)),
  ]))),
].join(',\n') + '\n}\n';
if (args.verify) {
  assert.equal(sha(report), sha(readFileSync(new URL('receipt.json', import.meta.url))),
    'Receipt differs from fresh Collider replay');
  console.log('Verified Wasm terms, rational field histories and complete X/Y laws on three backgrounds.');
} else {
  process.stdout.write(report);
}
