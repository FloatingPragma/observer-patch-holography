// Second method for the test "the seam field acts on charged matter": the Large Defect Collider.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/seam_field_on_matter/collider_check.mjs [COLLIDER]
// COLLIDER is a checkout of https://github.com/muellerberndt/large-defect-collider (default: the folder
// large-defect-collider beside the RER checkout).
//
// It shares no code with the Python scripts of this folder:
//   material terms   compiled kernel of the Collider (docs/LSS/engine/lss.wasm, src/electric.rs), checked
//                    against its receipt
//   seams and faces  docs/LSS/electric-field.js (BigInt rationals, one sharp word per field object)
//   Level 1 sphere   docs/LSS/native-settlement.js, rebuilt from the registered seed
// The one shared input is data: the 30 seams of the registered cell, written out below. compare_methods.py
// checks them against model/executable_model/carrier.py. The designs D1, D2, D3 and the planted link phase are
// those of interference.py. A list of alternatives, each with its own Collider field object, and the face step
// on every alternative with its amplitude unchanged are bookkeeping of this script.
// Writes collider-check.json beside this file.
import fs from 'node:fs';
import crypto from 'node:crypto';
import path from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = path.resolve(process.argv[2] || path.join(RER, '..', 'large-defect-collider'));
const LSS = path.join(COLLIDER, 'docs', 'LSS');
const RELEASE = '20261203-electric-seams-v1';
const sha = name => crypto.createHash('sha256').update(fs.readFileSync(path.join(LSS, name))).digest('hex');
const load = name => import(pathToFileURL(path.join(LSS, name)).href);
const MODULES = ['electric-field.js', 'native-settlement.js', 'native-preparation.js', 'whole-sphere.js',
  'sphere-frame.js', 'sphere-geometry.js', 'causal-set.js'];
const moduleDigests = Object.fromEntries(MODULES.map(name => ['docs/LSS/' + name, sha(name)]));
const {ElectricField, rational, materialTerms} = await load('electric-field.js');
const {nativeRegion, settle} = await load('native-settlement.js');

// ---- kernel, checked against its receipt
const wasm = fs.readFileSync(path.join(LSS, 'engine', 'lss.wasm'));
const receipt = JSON.parse(fs.readFileSync(path.join(LSS, 'engine', 'module.json')));
const digest = crypto.createHash('sha256').update(wasm).digest('hex');
if (digest !== receipt.sha256) throw Error('The compiled engine differs from its receipt.');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
if (kernel.electric_abi_version() !== 1) throw Error('Kernel version');

// ---- rationals
const R = (n, d = 1n) => rational(n, d);
const radd = (a, b) => R(a.n * b.d + b.n * a.d, a.d * b.d);
const rsub = (a, b) => R(a.n * b.d - b.n * a.d, a.d * b.d);
const rstr = a => a.d === 1n ? String(a.n) : a.n + '/' + a.d;
const req = (a, b) => a.n === b.n && a.d === b.d;
const THIRD = R(1, 3), ZERO = R(0);
const VACANT = 0, UP = 4, DOWN = 5, DOUBLE = 6;

// ---- charts
function chartOf(ports, edges, faces) {
  edges = edges.map(([a, b]) => a < b ? [a, b] : [b, a]);
  return {ports, edges, faces};
}
function loopWord(cycle, value) {            // [a, b, value] entries with the oriented value
  return cycle.map((a, i) => [a, cycle[(i + 1) % cycle.length], value]);
}
function fieldOf(chart, entries) {
  const sum = new Map();
  for (const [a, b, v] of entries) {
    const [x, y, s] = a < b ? [a, b, 1n] : [b, a, -1n], k = x + '_' + y;
    sum.set(k, radd(sum.get(k) ?? ZERO, R(s * v.n, v.d)));
  }
  const initial = [...sum].map(([k, v]) => { const [x, y] = k.split('_').map(Number); return [x, y, v]; });
  return new ElectricField(chart.edges, chart.faces, initial);
}
function clone(f) {
  const g = Object.create(ElectricField.prototype);
  g.seams = new Map(f.seams);
  g.faces = new Map([...f.faces].map(([k, v]) => [k, {edges: v.edges, magnetic: v.magnetic}]));
  return g;
}
const word = f => [[...f.seams.values()], [...f.faces.values()].map(v => v.magnetic)];
const wsub = (u, v) => [u[0].map((x, i) => rsub(x, v[0][i])), u[1].map((x, i) => rsub(x, v[1][i]))];
const wkey = w => w[0].map(rstr).join(',') + ';' + w[1].map(rstr).join(',');
const nonzero = w => [w[0].filter(x => x.n !== 0n).length, w[1].filter(x => x.n !== 0n).length];

// ---- alternatives: amplitude [re, im] in exact binary fractions (or floats under a planted phase)
const scale = (z, c) => [z[0] * c, z[1] * c];
const turn = (z, phi) => [z[0] * Math.cos(phi) - z[1] * Math.sin(phi), z[0] * Math.sin(phi) + z[1] * Math.cos(phi)];
function operate(state, operation, a, b, {alpha = null, when = null} = {}) {
  const out = [];
  for (const L of state) {
    if (when && !when(L)) { out.push(L); continue; }
    const terms = materialTerms(kernel, operation, L.stocks.get(BigInt(a)), L.stocks.get(BigInt(b)));
    terms.forEach((t, branch) => {
      const field = clone(L.field), stocks = new Map(L.stocks);
      const done = field.compare(kernel, operation, stocks, a, b, branch);
      let amp = scale(L.amp, t.amplitudeHalves / 2);
      if (alpha && t.changeThirds) {
        const k = Math.min(a, b) + '_' + Math.max(a, b), v = alpha.get(k) ?? 0;
        amp = turn(amp, (a < b ? v : -v) * t.changeThirds);
      }
      const collars = t.coin === null ? L.collars : L.collars + `|${a}-${b}:${t.coin},${t.collar}`;
      if (!req(rsub(done.outward, done.prior), R(t.changeThirds))) throw Error('flux bookkeeping');
      out.push({amp, stocks, collars, field, ctrl: L.ctrl});
    });
  }
  return out;
}
function step(state) { for (const L of state) L.field.step(THIRD); return state; }
const matterKey = L => [L.ctrl, [...L.stocks].map(([p, s]) => p + ':' + s).join(','), L.collars].join('#');

// ---- readers
function interfere(state, indexOf, sign, shift = null, quadrature = false) {
  const groups = new Map();
  for (const L of state) {
    const [idx, rest] = indexOf(L);
    let w = word(L.field);
    if (shift && idx === 0) w = wsub(w, shift);
    const env = L.collars + '#' + rest + '#' + wkey(w);
    const g = groups.get(env) ?? [[0, 0], [0, 0]];
    const amp = quadrature && idx === 1 ? [-L.amp[1], L.amp[0]] : L.amp;
    g[idx] = [g[idx][0] + amp[0], g[idx][1] + amp[1]];
    groups.set(env, g);
  }
  let total = 0;
  for (const [x, y] of groups.values()) total += ((x[0] + sign * y[0]) ** 2 + (x[1] + sign * y[1]) ** 2) / 2;
  return total;
}
const pairIndex = (a, b) => L => {
  const s = [L.stocks.get(BigInt(a)), L.stocks.get(BigInt(b))];
  const rest = [...L.stocks].filter(([p]) => p !== BigInt(a) && p !== BigInt(b)).map(([p, v]) => p + ':' + v).join(',');
  if (s[0] === UP && s[1] === DOWN) return [0, rest];
  if (s[0] === DOWN && s[1] === UP) return [1, rest];
  throw Error('outside the weak pair');
};
const ctrlIndex = L => [L.ctrl, [...L.stocks].map(([p, v]) => p + ':' + v).join(',')];
function branchShift(state, indexOf) {
  const words = new Map();
  for (const L of state) { const k = L.collars + '#' + indexOf(L)[0]; if (!words.has(k)) words.set(k, word(L.field)); }
  let shift = null;
  for (const [k, w] of words) if (k.endsWith('#0')) {
    const d = wsub(w, words.get(k.slice(0, -1) + '1'));
    if (shift && wkey(shift) !== wkey(d)) throw Error('collar-dependent field difference');
    shift = d;
  }
  return shift;
}
const both = (state, indexOf, sign, shift) => ({
  matter: [interfere(state, indexOf, sign), interfere(state, indexOf, sign, null, true)],
  joint: [interfere(state, indexOf, sign, shift), interfere(state, indexOf, sign, shift, true)]});

// ---- designs (the schedules of interference.py)
const SETTINGS = {forward: 1n, blank: 0n, reverse: -1n};
function incident(chart, base, cycle, k, extra = []) {
  const entries = [...base, ...loopWord(cycle, R(3n * k)), ...extra.map(([a, b, v]) => [a, b, R(v * k)])];
  const f = fieldOf(chart, entries);
  f.step(THIRD);
  return f;
}
const stocksOf = (chart, background, changes) => {
  const m = new Map(chart.ports.map(p => [BigInt(p), background(p)]));
  for (const [p, s] of changes) m.set(BigInt(p), s);
  return m;
};
function runD1(chart, field, background, a, b, transports, alpha = null) {
  let state = [{amp: [1, 0], stocks: stocksOf(chart, background, [[a, DOUBLE], [b, VACANT]]), collars: '', field, ctrl: null}];
  state = operate(state, 'repair', a, b);
  for (const [x, y] of transports) { step(state); state = operate(state, 'exchange', x, y, {alpha}); }
  return step(state);
}
function runCtrl(chart, field, stocks, program, alpha = null) {
  const h = Math.SQRT1_2;
  let state = [0, 1].map(ctrl => ({amp: [h, 0], stocks: new Map(stocks), collars: '', field: clone(field), ctrl}));
  for (const item of program) {
    if (item[0] === 'step') step(state);
    else state = operate(state, 'exchange', item[1], item[2], {alpha, when: L => L.ctrl === item[3]});
  }
  return state;
}

// ---- carriers
const CELL_SEAMS = [[0, 1], [0, 5], [0, 7], [0, 10], [0, 11], [1, 5], [1, 7], [1, 8], [1, 9], [2, 3], [2, 4], [2, 6],
  [2, 10], [2, 11], [3, 4], [3, 6], [3, 8], [3, 9], [4, 5], [4, 9], [4, 11], [5, 9], [5, 11], [6, 7], [6, 8], [6, 10],
  [7, 8], [7, 10], [8, 9], [10, 11]];
const adjacent = new Set(CELL_SEAMS.map(([a, b]) => a + '_' + b));
const cellFaces = [];
for (let a = 0; a < 12; a++) for (let b = a + 1; b < 12; b++) for (let c = b + 1; c < 12; c++)
  if (adjacent.has(a + '_' + b) && adjacent.has(b + '_' + c) && adjacent.has(a + '_' + c)) cellFaces.push([a, b, c]);
const cell = chartOf([...Array(12).keys()], CELL_SEAMS, cellFaces);

const region = nativeRegion({level: 1}), settled = settle(region), n = region.owners;
const enrolled = [], adjacency = Array.from({length: n}, () => new Set()), strict = [];
for (let a = 0; a < n; a++) for (let s = 0; s < 3; s++) {
  const b = region.peers[3 * a + s], t = region.back[3 * a + s];
  if (a < b && (settled.offered[a] >> s & 1) && (settled.offered[b] >> t & 1)) {
    enrolled.push([a, b]); adjacency[a].add(b); adjacency[b].add(a);
    if ((settled.words[3 * a + s] >> 4) === 1) strict.push([a, b, settled.ranks[3 * a + s]]);
  }
}
const routes = new Map();
for (let origin = 0; origin < n; origin++) {
  const walk = trail => {
    for (const next of [...adjacency[trail.at(-1)]].sort((x, y) => x - y)) {
      if (next === origin && trail.length >= 3) {
        const r = trail[1] < trail.at(-1) ? trail : [trail[0], ...trail.slice(1).reverse()];
        routes.set(r.join(','), r);
      } else if (next > origin && !trail.includes(next) && trail.length < 6) walk([...trail, next]);
    }
  };
  walk([origin]);
}
const faces1 = [...routes.values()].sort((x, y) => x.length - y.length || x.join(',').localeCompare(y.join(','), 'en', {numeric: true}));
const shortest = Math.min(...faces1.map(f => f.length));
const route = faces1.filter(f => f.length === shortest).sort((x, y) => Math.min(...x) - Math.min(...y))[0];
const sphere = chartOf([...Array(n).keys()], enrolled, faces1);
const onFace = new Set(faces1.flatMap(f => f.map((a, i) => { const b = f[(i + 1) % f.length]; return Math.min(a, b) + '_' + Math.max(a, b); })));
const freeSeam = enrolled.filter(([a, b]) => !onFace.has(a + '_' + b)).sort((x, y) => x[0] - y[0] || x[1] - y[1])[0];
const home = p => settled.home[p] === 0 ? VACANT : settled.home[p] === 2 ? DOUBLE : UP;
const sphereBackground = p => [28, 18, 1].includes(p) ? UP : home(p);

const CASES = {
  'one cell, face (0, 1, 7)': {chart: cell, cycle: [0, 1, 7], base: [[0, 5, R(-3)]], background: () => UP,
    d1: {a: 0, b: 1, transports: [[1, 7], [7, 0], [0, 1], [7, 0]]},
    d2: {at: 1, partner: 0, birth: [0, 1, R(3)], loop: [[1, 7], [7, 0], [0, 1]]},
    d3: {at: 1, to: 7, extra: []}},
  'Level 1 sphere, route (1, 18, 28, 66, 25)': {chart: sphere, cycle: route, base: [], background: sphereBackground,
    d1: {a: 25, b: 66, transports: [[66, 28], [28, 18], [18, 1], [1, 25], [25, 66], [1, 25]]},
    d2: {at: 66, partner: 25, birth: [25, 66, R(3)], loop: [[66, 28], [28, 18], [18, 1], [1, 25], [25, 66]]},
    d3: {at: freeSeam[0], to: freeSeam[1], extra: [[freeSeam[0], freeSeam[1], 3n]]}},
};

const out = {
  release: RELEASE, seed: region.seed.toString(),
  inputs_sha256: {'docs/LSS/engine/lss.wasm': digest, ...moduleDigests},
  engine: {sha256: digest, electric_pin: receipt.electric_pin},
  cell_seams: CELL_SEAMS,
  level1: {owners: n, enrolled_seams: enrolled.length, strict_seams_with_rank: strict, faces: faces1.length,
    smallest_route: route, face_free_seam: freeSeam, home_loads_on_route: Object.fromEntries(route.map(p => [p, settled.home[p]])),
    services: {strict: settled.strict, quiet: settled.quiet, abstained: settled.abstained}},
  kernel_terms_operation_left_right_new_left_new_right_amplitude_halves_coin_collar_change: [], cases: {}};
const kernelTerms = out.kernel_terms_operation_left_right_new_left_new_right_amplitude_halves_coin_collar_change;
for (const op of ['repair', 'exchange', 'withhold'])
  for (let l = 0; l < 7; l++) for (let r = 0; r < 7; r++)
    for (const t of materialTerms(kernel, op, l, r))
      kernelTerms.push([op, l, r, t.left, t.right, t.amplitudeHalves, t.coin, t.collar, t.changeThirds]);

for (const [title, c] of Object.entries(CASES)) {
  const {chart, cycle, base, background} = c, report = {};
  const circulation = 3 * cycle.length;
  const faceKey = cycle.map(BigInt).join(',');
  const fields = Object.fromEntries(Object.entries(SETTINGS).map(([name, k]) => [name, incident(chart, base, cycle, k)]));
  report.face_value_thirds_at_start = Object.fromEntries(Object.entries(fields).map(([name, f]) => [name, rstr(f.faces.get(faceKey).magnetic)]));

  // D1
  const {a, b, transports} = c.d1, idx1 = pairIndex(a, b);
  const runs1 = Object.fromEntries(Object.entries(fields).map(([name, f]) => [name, runD1(chart, clone(f), background, a, b, transports)]));
  const shifts1 = Object.values(runs1).map(st => wkey(branchShift(st, idx1)));
  if (new Set(shifts1).size !== 1) throw Error('D1: the field difference depends on S');
  const shift1 = branchShift(runs1.blank, idx1);
  const matter1 = Object.values(runs1).map(st => st.map(L => L.amp + '@' + matterKey(L)).join(';'));
  if (new Set(matter1).size !== 1) throw Error('D1: matter terms depend on S');
  report.D1 = {registers: nonzero(shift1),
    readings: Object.fromEntries(Object.entries(runs1).map(([name, st]) => [name, both(st, idx1, -1, shift1)])), planted: {}};
  for (const [label, turns] of [['1/6 turn', 1 / 6], ['1/360 turn', 1 / 360], ['2^-20 turn', 2 ** -20]]) {
    const theta = 2 * Math.PI * turns;
    const alpha = new Map(loopWord(cycle, theta / circulation).map(([x, y, v]) => [Math.min(x, y) + '_' + Math.max(x, y), x < y ? v : -v]));
    const st = runD1(chart, clone(fields.blank), background, a, b, transports, alpha);
    report.D1.planted[label] = {...both(st, idx1, -1, shift1), closed_form: [(1 + Math.cos(theta)) / 2, Math.sin(theta) / 2]};
  }

  // D2
  const d2 = c.d2;
  const stocks2 = stocksOf(chart, background, [[d2.at, DOWN], [d2.partner, UP]]);
  const program2 = [...d2.loop.flatMap(([x, y]) => [['step'], ['swap', x, y, 1]]), ['step']];
  const fields2 = Object.fromEntries(Object.entries(SETTINGS).map(([name, k]) => [name, incident(chart, [...base, d2.birth], cycle, k)]));
  const runs2 = Object.fromEntries(Object.entries(fields2).map(([name, f]) => [name, runCtrl(chart, f, stocks2, program2)]));
  const shifts2 = Object.values(runs2).map(st => wkey(branchShift(st, ctrlIndex)));
  if (new Set(shifts2).size !== 1) throw Error('D2: the field difference depends on S');
  const shift2 = branchShift(runs2.blank, ctrlIndex);
  report.D2 = {registers: nonzero(shift2),
    readings: Object.fromEntries(Object.entries(runs2).map(([name, st]) => [name, both(st, ctrlIndex, +1, shift2)])), planted: {}};
  for (const [label, turns] of [['1/6 turn', 1 / 6], ['1/360 turn', 1 / 360], ['2^-20 turn', 2 ** -20]]) {
    const theta = 2 * Math.PI * turns;
    const alpha = new Map(loopWord(cycle, theta / circulation).map(([x, y, v]) => [Math.min(x, y) + '_' + Math.max(x, y), x < y ? v : -v]));
    report.D2.planted[label] = {...both(runCtrl(chart, fields2.blank, stocks2, program2, alpha), ctrlIndex, +1, shift2),
      closed_form: [(1 + Math.cos(theta)) / 2, Math.sin(theta) / 2]};
  }

  // D3
  const d3 = c.d3;
  const stocks3 = stocksOf(chart, background, [[d3.at, DOWN], [d3.to, UP]]);
  const program3 = [['swap', d3.at, d3.to, 0], ['step'], ['swap', d3.at, d3.to, 1], ['step']];
  const fields3 = Object.fromEntries(Object.entries(SETTINGS).map(([name, k]) => [name, incident(chart, base, cycle, k, d3.extra)]));
  const runs3 = Object.fromEntries(Object.entries(fields3).map(([name, f]) => [name, runCtrl(chart, f, stocks3, program3)]));
  const shifts3 = Object.values(runs3).map(st => wkey(branchShift(st, ctrlIndex)));
  if (new Set(shifts3).size !== 1) throw Error('D3: the field difference depends on S');
  const shift3 = branchShift(runs3.blank, ctrlIndex);
  report.D3 = {crossed_seam: [Math.min(d3.at, d3.to), Math.max(d3.at, d3.to)], registers: nonzero(shift3),
    seam_value_thirds_at_start: Object.fromEntries(Object.entries(fields3).map(([name, f]) => [name, rstr(f.read(Math.min(d3.at, d3.to), Math.max(d3.at, d3.to)))])),
    readings: Object.fromEntries(Object.entries(runs3).map(([name, st]) => [name, both(st, ctrlIndex, +1, shift3)]))};
  out.cases[title] = report;
}

// ---- compact JSON: one key per line, a list without objects on one line, a long list of rows wrapped
function compact(value, depth = 0) {
  const pad = ' '.repeat(depth + 1), close = ' '.repeat(depth);
  const flat = v => JSON.stringify(v).replace(/,/g, ', ').replace(/":/g, '": ');
  if (Array.isArray(value)) {
    const text = flat(value);
    if (text.length <= 120 || !value.every(Array.isArray)) return text;
    const lines = [];
    let line = '';
    for (const item of value.map(flat)) {
      if (line && line.length + item.length > 116) { lines.push(line); line = ''; }
      line += (line ? ', ' : '') + item;
    }
    return '[\n' + [...lines, line].map(part => pad + part).join(',\n') + '\n' + close + ']';
  }
  if (value && typeof value === 'object') {
    const body = Object.entries(value).map(([key, item]) => pad + JSON.stringify(key) + ': ' + compact(item, depth + 1));
    return '{\n' + body.join(',\n') + '\n' + close + '}';
  }
  return JSON.stringify(value);
}
const text = compact(out) + '\n';
fs.writeFileSync(path.join(HERE, 'collider-check.json'), text);
const brief = {...out};
delete brief.kernel_terms_operation_left_right_new_left_new_right_amplitude_halves_coin_collar_change;
console.log(compact(brief));
