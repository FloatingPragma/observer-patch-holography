// Second method for the mirror comparison of one native strict birth (row 25, Reciprocal Seam).
//
// From the RER root, after export_frame.py:
//
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/second_method.mjs [COLLIDER]
//
// COLLIDER is a checkout of the Large Defect Collider (default: the folder large-defect-collider beside the RER
// checkout).
//
// It shares no code with the Python scripts of this folder:
//   material terms   compiled kernel of the Collider (docs/LSS/engine/lss.wasm, src/electric.rs), checked against
//                    its receipt, read through materialTerms of docs/LSS/electric-field.js
//   arithmetic       complex doubles written out below; no exact field, no linear solve
//   solution spaces  decided by invariants: traces of words exclude a map, a closed-form matrix exhibits one
// The one shared input is data: frame.json, the registered port frames and the 30 cell seams as written by
// export_frame.py. The port projectors, the turn, the blades, the trial menu and the terminal pair reader are
// written here from the specification (step 4), make_tables.py and the text of weak_pointers.
// The two reflected arms of the turn records follow the declarations of outcome_law.py: the mirror arm reverses
// every exposure, the same-exposure arm keeps it. Agreement of the two methods checks the arithmetic.
// Writes second-method.json beside this file.
import fs from 'node:fs';
import crypto from 'node:crypto';
import path from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || path.resolve(HERE, '..', '..', '..', '..', '..', '..');
const COLLIDER = path.resolve(process.argv[2] || path.join(RER, '..', 'large-defect-collider'));
const LSS = path.join(COLLIDER, 'docs', 'LSS');
const digestOf = file => crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex');

// ---- kernel, checked against its receipt
const wasm = fs.readFileSync(path.join(LSS, 'engine', 'lss.wasm'));
const receipt = JSON.parse(fs.readFileSync(path.join(LSS, 'engine', 'module.json')));
if (digestOf(path.join(LSS, 'engine', 'lss.wasm')) !== receipt.sha256) throw Error('Kernel differs from its receipt.');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
if (kernel.electric_abi_version() !== 1) throw Error('Kernel version');
const {materialTerms} = await import(pathToFileURL(path.join(LSS, 'electric-field.js')).href);
const CHARGE = [0, 1, 1, 1, 0, -3, -3];
const UP = 4, DOWN = 5, DOUBLE = 6, VACANT = 0;

// ---- complex numbers and matrices
const c = (re, im = 0) => [re, im];
const add = (a, b) => [a[0] + b[0], a[1] + b[1]];
const sub = (a, b) => [a[0] - b[0], a[1] - b[1]];
const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
const conj = a => [a[0], -a[1]];
const scale = (s, a) => [s * a[0], s * a[1]];
const abs = a => Math.hypot(a[0], a[1]);
const ZERO = c(0), ONE = c(1), I = c(0, 1);
const zeros = (n, m = n) => Array.from({length: n}, () => Array.from({length: m}, () => ZERO));
const eye = n => Array.from({length: n}, (_, i) => Array.from({length: n}, (_, j) => (i === j ? ONE : ZERO)));
const mm = (A, B) => A.map(row => B[0].map((_, j) => row.reduce((s, x, k) => add(s, mul(x, B[k][j])), ZERO)));
const madd = (A, B, s = 1) => A.map((row, i) => row.map((x, j) => add(x, scale(s, B[i][j]))));
const mscale = (z, A) => A.map(row => row.map(x => mul(z, x)));
const dag = A => A[0].map((_, j) => A.map(row => conj(row[j])));
const mconj = A => A.map(row => row.map(conj));
const trace = A => A.reduce((s, row, i) => add(s, row[i]), ZERO);
const dist = (A, B) => Math.max(...A.flatMap((row, i) => row.map((x, j) => abs(sub(x, B[i][j])))));
const block = (C3, W2) => {
  const out = zeros(5);
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) out[i][j] = C3[i][j];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) out[3 + i][3 + j] = W2[i][j];
  return out;
};
const PAULI = [[[ZERO, ONE], [ONE, ZERO]], [[ZERO, c(0, -1)], [I, ZERO]], [[ONE, ZERO], [ZERO, c(-1)]]];

// ---- frames (data)
const frameFile = path.join(HERE, 'frame.json');
const frame = JSON.parse(fs.readFileSync(frameFile));
const frac = s => { const [n, d] = s.split('/'); return Number(n) / (d ? Number(d) : 1); };
const R5 = Math.sqrt(5);
const coords = table => table.map(port => port.map(([a, b]) => frac(a) + frac(b) * R5));
const V = coords(frame.slow_frame_v), W = coords(frame.conjugate_frame_w);
const unit = v => { const n = Math.hypot(...v); return v.map(x => x / n); };
const VH = V.map(unit), WH = W.map(unit);
// independent checks of the data: the conjugate frame is the Galois conjugate, seams are the nearest neighbours,
// and the two frames are eigenvectors of the cell Laplacian at 5 - sqrt5 and 5 + sqrt5
const seamSet = new Set(frame.seams.map(([a, b]) => Math.min(a, b) + '_' + Math.max(a, b)));
for (let p = 0; p < 12; p++) for (let i = 0; i < 3; i++) {
  const [a, b] = frame.slow_frame_v[p][i], [a2, b2] = frame.conjugate_frame_w[p][i];
  if (frac(a) !== frac(a2) || frac(b) !== -frac(b2)) throw Error('conjugate frame');
}
for (let a = 0; a < 12; a++) for (let b = a + 1; b < 12; b++) {
  const d2 = V[a].reduce((s, x, i) => s + (x - V[b][i]) ** 2, 0);
  if ((Math.abs(d2 - 4) < 1e-9) !== seamSet.has(a + '_' + b)) throw Error('seams are not the nearest neighbours');
}
for (const [vectors, level] of [[V, 5 - R5], [W, 5 + R5]]) for (let p = 0; p < 12; p++) for (let i = 0; i < 3; i++) {
  let acc = 5 * vectors[p][i];
  for (let q = 0; q < 12; q++) if (seamSet.has(Math.min(p, q) + '_' + Math.max(p, q))) acc -= vectors[q][i];
  if (Math.abs(acc - level * vectors[p][i]) > 1e-9) throw Error('Laplacian level');
}

// ---- projectors, generators, turns (specification step 4; make_tables.py lines 22 to 30)
function colourProjector(v) {
  const [x, y, z] = v, cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]];
  return cross.map((row, i) => row.map((cr, j) => c(((i === j ? 1 : 0) - v[i] * v[j]) / 2, -cr / 2)));
}
function weakProjector(w) {
  let out = mscale(c(0.5), eye(2));
  w.forEach((x, k) => { out = madd(out, mscale(c(x / 2), PAULI[k])); });
  return out;
}
const lawFrames = (colour, weak) => colour.map((v, p) => [colourProjector(v), weakProjector(weak[p])]);
const PROJ = lawFrames(VH, WH);
const generator = (p, proj = PROJ) => block(proj[p][0], mscale(c(-1), proj[p][1]));
const expi = t => c(Math.cos(t), Math.sin(t));
const weakPulse = (p, t, proj = PROJ) => madd(eye(2), mscale(sub(expi(-t), ONE), proj[p][1]));
const H = Array.from({length: 12}, (_, p) => generator(p));

// ---- port relabellings: automorphisms of the seam graph by backtracking
const adj = Array.from({length: 12}, (_, a) => Array.from({length: 12}, (_, b) => seamSet.has(Math.min(a, b) + '_' + Math.max(a, b))));
const maps = [];
(function place(m, used) {
  const i = m.length;
  if (i === 12) { maps.push(m.slice()); return; }
  for (let v = 0; v < 12; v++) {
    if (used[v] || !m.every((mv, j) => adj[i][j] === adj[v][mv])) continue;
    used[v] = true; m.push(v); place(m, used); m.pop(); used[v] = false;
  }
})([], Array(12).fill(false));
if (maps.length !== 120) throw Error('automorphisms');
const det3 = M => M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
  + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
function inv3(M) {
  const d = det3(M), out = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) {
    const a = (i + 1) % 3, b = (i + 2) % 3, e = (j + 1) % 3, f = (j + 2) % 3;
    out[j][i] = (M[a][e] * M[b][f] - M[a][f] * M[b][e]) / d;
  }
  return out;
}
const rmm = (A, B) => A.map(row => B[0].map((_, j) => row.reduce((s, x, k) => s + x * B[k][j], 0)));
const cols = (vectors, ports) => [0, 1, 2].map(i => ports.map(p => vectors[p][i]));
function frameMatrix(g, vectors) {                 // S with S x_p = x_g(p)
  const S = rmm(cols(vectors, [g[0], g[1], g[5]]), inv3(cols(vectors, [0, 1, 5])));
  for (let p = 0; p < 12; p++) for (let i = 0; i < 3; i++) {
    const image = S[i].reduce((s, x, k) => s + x * vectors[p][k], 0);
    if (Math.abs(image - vectors[g[p]][i]) > 1e-9) throw Error('frame matrix');
  }
  return S;
}
const real5 = M => M.map(row => row.map(x => c(x)));
function su2(R) {                                  // u with u (n.sigma) u^dagger = (R n).sigma, R proper
  const cosT = Math.max(-1, Math.min(1, (R[0][0] + R[1][1] + R[2][2] - 1) / 2)), theta = Math.acos(cosT);
  let n;
  if (Math.abs(theta - Math.PI) < 1e-9) {          // half turn: axis from (R + 1)/2 = n n^T
    const k = [0, 1, 2].reduce((best, i) => (R[i][i] > R[best][best] ? i : best), 0);
    n = unit([0, 1, 2].map(i => (R[i][k] + (i === k ? 1 : 0)) / 2));
  } else if (theta < 1e-9) return eye(2);
  else n = [R[2][1] - R[1][2], R[0][2] - R[2][0], R[1][0] - R[0][1]].map(x => x / (2 * Math.sin(theta)));
  let ns = zeros(2);
  n.forEach((x, k) => { ns = madd(ns, mscale(c(x), PAULI[k])); });
  return madd(mscale(c(Math.cos(theta / 2)), eye(2)), mscale(c(0, -Math.sin(theta / 2)), ns));
}
const key = g => g.join(',');
const MIRROR_X = [0, 7, 4, 3, 2, 10, 9, 1, 8, 6, 5, 11], MIRROR_Y = [11, 4, 7, 8, 1, 5, 6, 2, 3, 9, 10, 0];

// ---- deciding number 1: which relabellings have a unitary or an antiunitary code map
const tri = Array.from({length: 12}, (_, a) => Array.from({length: 12}, (_, b) => {
  const ab = mm(H[a], H[b]);
  return Array.from({length: 12}, (_, d) => trace(mm(ab, H[d])));
}));
const QC = [1, 1, 1, 0, -3];
const heights = WH.map(w => w[2]);
const summary = {proper: 0, improper: 0, improper_unitary_excluded_by_a_trace: 0, smallest_trace_gap: Infinity,
  improper_antiunitary_closed_form_residual: 0, proper_unitary_closed_form_residual: 0,
  improper_with_charge: [], proper_with_charge: [], smallest_height_gap_among_the_others: Infinity};
for (const g of maps) {
  const S = frameMatrix(g, V), Sw = frameMatrix(g, W), d = Math.round(det3(S));
  let gapSame = 0, gapConj = 0;
  for (let a = 0; a < 12; a++) for (let b = 0; b < 12; b++) for (let e = 0; e < 12; e++) {
    const image = tri[g[a]][g[b]][g[e]];
    gapSame = Math.max(gapSame, abs(sub(image, tri[a][b][e])));
    gapConj = Math.max(gapConj, abs(sub(image, conj(tri[a][b][e]))));
  }
  const heightGap = Math.max(...heights.map((z, p) => Math.abs(heights[g[p]] - z)));
  if (d === 1) {
    summary.proper++;
    if (gapSame > 1e-12) throw Error('a proper map changes a trace');
    const X = block(real5(S), su2(Sw));            // the lift: rotation on colour, its SU(2) lift on weak
    const res = Math.max(...H.map((Hp, p) => dist(mm(X, mm(Hp, dag(X))), H[g[p]])));
    summary.proper_unitary_closed_form_residual = Math.max(summary.proper_unitary_closed_form_residual, res);
    if (heightGap < 1e-12) summary.proper_with_charge.push(g);
    else summary.smallest_height_gap_among_the_others = Math.min(summary.smallest_height_gap_among_the_others, heightGap);
  } else {
    summary.improper++;
    // a unitary X with X H_p X^dagger = H_g(p) would keep every trace of a word
    if (gapSame > 1e-3) summary.improper_unitary_excluded_by_a_trace++;
    summary.smallest_trace_gap = Math.min(summary.smallest_trace_gap, gapSame);
    if (gapConj > 1e-12) throw Error('an improper map is not the conjugate on traces');
    // closed form X K: colour S, weak u(-S') (i sigma_y); X conj(H_p) X^dagger = H_g(p)
    const minus = Sw.map(row => row.map(x => -x));
    const X = block(real5(S), mm(su2(minus), [[ZERO, ONE], [c(-1), ZERO]]));
    const res = Math.max(...H.map((Hp, p) => dist(mm(X, mm(mconj(Hp), dag(X))), H[g[p]])));
    summary.improper_antiunitary_closed_form_residual = Math.max(summary.improper_antiunitary_closed_form_residual, res);
    // the code charge reader is kept exactly when every port keeps its height z_p = tr-invariant of Q and H_p
    if (heightGap < 1e-12) {
      const q = QC.map((x, i) => QC.map((_, j) => (i === j ? c(x) : ZERO)));
      if (dist(mm(X, q), mm(q, X)) > 1e-12) throw Error('charge reader');
      summary.improper_with_charge.push(g);
    } else summary.smallest_height_gap_among_the_others = Math.min(summary.smallest_height_gap_among_the_others, heightGap);
  }
}
// dimension of the algebra generated by the twelve generators: 13 = 9 + 4, so its commutant has dimension 2
const basis = [];
function addVector(M) {
  let v = M.flat().map(x => x.slice());
  for (const b of basis) {
    const coeff = b.reduce((s, x, i) => add(s, mul(conj(x), v[i])), ZERO);
    v = v.map((x, i) => sub(x, mul(coeff, b[i])));
  }
  const norm = Math.sqrt(v.reduce((s, x) => s + x[0] ** 2 + x[1] ** 2, 0));
  if (norm > 1e-9) basis.push(v.map(x => scale(1 / norm, x)));
}
for (let a = 0; a < 12; a++) { addVector(H[a]); for (let b = 0; b < 12; b++) { const ab = mm(H[a], H[b]); addVector(ab); for (let e = 0; e < 12; e++) addVector(mm(ab, H[e])); } }
summary.dimension_of_the_generated_algebra = basis.length;

// ---- analyzers and readers
const OUT = [1, 0, -1];
function spectral(B) {
  const B2 = mm(B, B);
  return {1: mscale(c(0.5), madd(B2, B)), 0: madd(eye(5), B2, -1), '-1': mscale(c(0.5), madd(B2, B, -1))};
}
function blades() {                                // the 24 blades in the registered order of probe_blades
  const unitM = (a, b) => { const m = zeros(5); m[a][b] = ONE; return m; };
  const out = [];
  for (let a = 0; a < 4; a++) out.push(madd(unitM(a, a), unitM(a + 1, a + 1), -1));
  for (let a = 0; a < 5; a++) for (let b = a + 1; b < 5; b++) {
    out.push(madd(unitM(a, b), unitM(b, a)));
    out.push(mscale(I, madd(unitM(a, b), unitM(b, a), -1)));
  }
  return out;
}
const weakBlock = M => [[M[3][3], M[3][4]], [M[4][3], M[4][4]]];
const menuOf = proj => [...blades(), ...Array.from({length: 12}, (_, p) => generator(p, proj))];
const blocksOf = B => Object.fromEntries(OUT.map(l => [l, weakBlock(spectral(B)[l])]));
function birth(orientation, phase = null) {        // completed terms of the strict write, from the kernel
  const [left, right] = orientation === 'DV' ? [DOUBLE, VACANT] : [VACANT, DOUBLE];
  return materialTerms(kernel, 'repair', left, right).map(t => {
    let amp = c(t.amplitudeHalves / 2);
    if (phase && t.left === DOWN && t.right === UP) amp = mul(amp, phase);
    return {a: t.left, b: t.right, flux: t.changeThirds, amp, collar: t.coin + ':' + t.collar};
  });
}
function jointLaw(terms, WA, WB, mode) {
  const out = new Map();
  for (const t1 of terms) for (const t2 of terms) {
    if (t1.collar !== t2.collar) continue;
    if (mode === 'connected') { if (t1.flux - t2.flux !== CHARGE[t1.a] - CHARGE[t2.a]) continue; } else if (t1.flux !== t2.flux) continue;
    const weight = mul(conj(t1.amp), t2.amp);
    for (const l of OUT) for (const m of OUT) {
      const value = mul(weight, mul(WA[l][t1.a - UP][t2.a - UP], WB[m][t1.b - UP][t2.b - UP]));
      const k = (mode === 'sharp' ? [t1.collar, t1.flux, l, m] : [t1.collar, l, m]).join('|');
      out.set(k, add(out.get(k) ?? ZERO, value));
    }
  }
  return out;
}
const lawGap = (A, B) => Math.max(0, ...[...new Set([...A.keys(), ...B.keys()])].map(k => abs(sub(A.get(k) ?? ZERO, B.get(k) ?? ZERO))));
const XMIRROR = {x: block(real5([[1, 0, 0], [0, -1, 0], [0, 0, -1]]), real5([[1, 0], [0, -1]])),
  y: block(real5([[1, 0, 0], [0, -1, 0], [0, 0, 1]]), real5([[1, 0], [0, 1]]))};
const reflect = (B, X) => mm(X, mm(mconj(B), dag(X)));

// ---- deciding number 2: static record, native against mirror x and mirror y
const menu = menuOf(PROJ), native = menu.map(blocksOf);
const staticRecord = {};
for (const [name, g] of [['x', MIRROR_X], ['y', MIRROR_Y]]) {
  const X = XMIRROR[name];
  for (let p = 0; p < 12; p++) if (dist(reflect(menu[24 + p], X), menu[24 + g[p]]) > 1e-12) throw Error('port-frame image');
  const mirror = menu.map(B => blocksOf(reflect(B, X)));
  const row = {};
  for (const orientation of ['DV', 'VD']) {
    const terms = birth(orientation);
    for (const mode of ['sharp', 'connected']) {
      let gap = 0, entries = 0;
      for (let a = 0; a < 36; a++) for (let b = 0; b < 36; b++) {
        const A = jointLaw(terms, native[a], native[b], mode), B = jointLaw(terms, mirror[a], mirror[b], mode);
        gap = Math.max(gap, lawGap(A, B));
        entries += [...A.values()].filter(v => abs(v) > 1e-14).length;
      }
      row[orientation + ' ' + mode] = {nonzero_entries: entries, largest_native_minus_mirror: gap};
    }
  }
  staticRecord['mirror ' + name] = row;
}
const termsDV = birth('DV');
const singleOwner = native.map(blocks => OUT.map(l => [0, 1].map(m => blocks[l][m][m][0])));
const bothLines = Array.from({length: 12}, (_, p) => Array.from({length: 12}, (_, q) => {
  const law = jointLaw(termsDV, native[24 + p], native[24 + q], 'connected');
  return [...law].filter(([k]) => k.endsWith('|-1|-1')).reduce((s, [, v]) => s + v[0], 0);
}));

// ---- deciding number 3: turn records with the terminal pair reader (seam unread), booked return on the seam
const MENU = [[]];
for (let p = 0; p < 12; p++) for (const s of [1, -1]) MENU.push([[p, s]]);
for (let a = 0; a < 12; a++) for (let b = 0; b < 12; b++) if (a !== b) MENU.push([[a, 1], [b, 1]]);
const weakTurn = (word, proj = PROJ, angle = Math.PI / 6) => word.reduce((U, [p, s]) => mm(weakPulse(p, s * angle, proj), U), eye(2));
function bookedReturn(terms, U) {
  const out = [];
  for (const t of terms) {
    const [x1] = materialTerms(kernel, 'exchange', t.a, t.b);             // A's half goes to B
    const flux1 = t.flux + x1.changeThirds, i = x1.right - UP;
    for (const k of [0, 1]) {
      const [x2] = materialTerms(kernel, 'exchange', x1.left, UP + k);    // return
      out.push({a: x2.left, b: x2.right, flux: flux1 + x2.changeThirds, amp: mul(t.amp, U[k][i]), collar: t.collar});
    }
  }
  return out;
}
function terminalTable(terms) {
  const sectors = new Map();
  for (const t of terms) {
    const k = t.collar + '|' + t.flux;
    if (!sectors.has(k)) sectors.set(k, zeros(2));
    const psi = sectors.get(k);
    psi[t.a - UP][t.b - UP] = add(psi[t.a - UP][t.b - UP], t.amp);
  }
  const T = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (const psi of sectors.values()) for (let x = 0; x < 3; x++) for (let y = 0; y < 3; y++) {
    let acc = ZERO;                                                      // <psi| sigma_x (x) sigma_y |psi>
    for (let a1 = 0; a1 < 2; a1++) for (let b1 = 0; b1 < 2; b1++) for (let a2 = 0; a2 < 2; a2++) for (let b2 = 0; b2 < 2; b2++)
      acc = add(acc, mul(mul(conj(psi[a1][b1]), psi[a2][b2]), mul(PAULI[x][a1][a2], PAULI[y][b1][b2])));
    T[x][y] += acc[0];
  }
  return T;
}
const tableOf = (orientation, word, proj = PROJ, angle = Math.PI / 6) =>
  terminalTable(bookedReturn(birth(orientation), weakTurn(word, proj, angle)));
const reverse = word => word.map(([p, s]) => [p, -s]);
// Tables keyed by the trial word: the 157 registered trials and the 132 ordered pairs with both exposures
// reversed. The registered menu books ordered pairs with positive exposures only, so the reflected copy of an
// ordered pair lies outside it.
function tablesFor(orientation, proj = PROJ, angle = Math.PI / 6) {
  const T = new Map();
  for (const word of [...MENU, ...MENU.slice(25).map(reverse)]) T.set(JSON.stringify(word), tableOf(orientation, word, proj, angle));
  return T;
}
const SIGNS = {x: [-1, 1, 1], y: [1, -1, 1]};
// Native table minus the table of the reflected apparatus: port labels g, weak axes with their signs, and every
// exposure reversed (mirror arm, keep = false) or kept (same-exposure arm, keep = true).
function differences(T, g, signs, keep) {
  return MENU.map(word => {
    const here = T.get(JSON.stringify(word));
    const there = T.get(JSON.stringify(word.map(([p, s]) => [g[p], keep ? s : -s])));
    return here.map((row, x) => row.map((v, y) => v - signs[x] * signs[y] * there[x][y]));
  });
}
function summarize(D) {
  const groups = {idle: [0, 1], 'single turns': [1, 25], 'ordered pairs': [25, 157]}, out = {};
  for (const [label, [from, to]] of Object.entries(groups)) {
    let entries = 0, trials = 0, largest = 0;
    for (let i = from; i < to; i++) {
      const n = D[i].flat().filter(v => Math.abs(v) > 1e-12).length;
      entries += n; trials += n > 0; largest = Math.max(largest, ...D[i].flat().map(Math.abs));
    }
    out[label] = {trials: to - from, trials_with_a_difference: trials, entries_that_differ: entries, largest_difference: largest};
  }
  return out;
}
const bothArms = (T, g, signs) => ({mirror_arm: summarize(differences(T, g, signs, false)),
  same_exposure_arm: summarize(differences(T, g, signs, true))});
const tables = {DV: tablesFor('DV'), VD: tablesFor('VD')};
const turnRecords = {};
for (const [name, g] of [['x', MIRROR_X], ['y', MIRROR_Y]]) for (const o of ['DV', 'VD'])
  turnRecords['mirror ' + name + ' ' + o] = bothArms(tables[o], g, SIGNS[name]);
const DX = differences(tables.DV, MIRROR_X, SIGNS.x, true);
const equalSigns = word => (1 + tables.DV.get(JSON.stringify(word))[2][1]) / 2;   // Z at A, Y at B; mirror x keeps both
const named = {
  'exposure pi/6 at port 1: P(Z at A and Y at B equal), native arm': equalSigns([[1, 1]]),
  'exposure -pi/6 at port 7: the same reading, mirror arm': equalSigns([[7, -1]]),
  'exposure pi/6 at port 7: the same reading, same-exposure arm': equalSigns([[7, 1]])};

// ---- controls
const controls = {};
controls.dwell_pi = {};
{
  const tablesPi = tablesFor('DV', PROJ, Math.PI);
  for (const [name, g] of [['x', MIRROR_X], ['y', MIRROR_Y]]) controls.dwell_pi['mirror ' + name] = bothArms(tablesPi, g, SIGNS[name]);
}
const mirrorX = menu.map(B => blocksOf(reflect(B, XMIRROR.x)));
const both = law => [...law].filter(([k]) => k.endsWith('|-1|-1')).reduce((s, [, v]) => s + v[0], 0);
controls.planted_phase = {};
for (const [label, chi] of [['chi = pi/6', Math.PI / 6], ['chi = pi/2', Math.PI / 2]]) {
  const terms = birth('DV', expi(chi)), row = {};
  for (const mode of ['sharp', 'connected']) {
    let gap = 0;
    for (let a = 0; a < 36; a++) for (let b = 0; b < 36; b++)
      gap = Math.max(gap, lawGap(jointLaw(terms, native[a], native[b], mode), jointLaw(terms, mirrorX[a], mirrorX[b], mode)));
    row[mode + ' largest_native_minus_mirror'] = gap;
  }
  row.named_native = both(jointLaw(terms, native[24 + 1], native[24 + 4], 'connected'));
  row.named_mirror = both(jointLaw(terms, mirrorX[24 + 1], mirrorX[24 + 4], 'connected'));
  controls.planted_phase[label] = row;
}
{                                                                         // twist of A's half about its mouth axis
  const twisted = angle => {
    const twist = weakPulse(3, angle), terms = [];
    for (const t of birth('DV')) for (const k of [0, 1]) terms.push({...t, a: UP + k, amp: mul(t.amp, twist[k][t.a - UP])});
    return terms;
  };
  const one = (terms, blocks, p) => 2 * [...jointLaw(terms, blocks[24 + p], blocks[24], 'sharp')]
    .filter(([k]) => k.split('|')[1] === '3' && k.split('|')[2] === '-1').reduce((s, [, v]) => s + v[0], 0);
  controls.planted_twist = {named_native: one(twisted(Math.PI / 6), native, 1),
    named_mirror_same_sense: one(twisted(Math.PI / 6), mirrorX, 1),
    named_mirror_twist_reflected: one(twisted(-Math.PI / 6), mirrorX, 1)};
}
function portDifferences(D, axes) {                                       // w_q^T D w_r for all port pairs
  return D.map(M => axes.map(wq => axes.map(wr => wq.reduce((s, x, i) => s + x * wr.reduce((t, y, j) => t + M[i][j] * y, 0), 0))));
}
function signTable(first, second, from, to) {
  const out = {reversed: 0, kept: 0, zero_in_both: 0, zero_in_one: 0};
  for (let i = from; i < to; i++) for (let q = 0; q < 12; q++) for (let r = 0; r < 12; r++) {
    const a = first[i][q][r], b = second[i][q][r], za = Math.abs(a) < 1e-12, zb = Math.abs(b) < 1e-12;
    if (za && zb) out.zero_in_both++; else if (za || zb) out.zero_in_one++; else out[(a > 0) !== (b > 0) ? 'reversed' : 'kept']++;
  }
  return out;
}
{
  const exchanged = lawFrames(WH, VH);                                    // colour from w, weak from v
  const conjugate = PROJ.map(([P, Q]) => [mconj(P), mconj(Q)]);
  const tablesExc = tablesFor('DV', exchanged), tablesCon = tablesFor('DV', conjugate);
  const reg = portDifferences(DX, WH);
  const exc = portDifferences(differences(tablesExc, MIRROR_X, SIGNS.x, true), VH);
  const con = portDifferences(differences(tablesCon, MIRROR_X, SIGNS.x, true), WH.map(([x, y, z]) => [x, -y, z]));
  controls.changed_laws = {
    'exchanged frames, mirror x': bothArms(tablesExc, MIRROR_X, SIGNS.x),
    'conjugate projectors, mirror x': bothArms(tablesCon, MIRROR_X, SIGNS.x),
    'same-exposure arm, single turns, exchanged frames against registered': signTable(reg, exc, 1, 25),
    'same-exposure arm, ordered pairs, exchanged frames against registered': signTable(reg, exc, 25, 157),
    'same-exposure arm, single turns, conjugate projectors against registered': signTable(reg, con, 1, 25),
    'same-exposure arm, ordered pairs, conjugate projectors against registered': signTable(reg, con, 25, 157)};
}

const WIDTH = 118;
function compact(value, depth = 0, lead = 0) {                            // the layout of result_file.py
  const text = JSON.stringify(value);
  if (value === null || typeof value !== 'object' || depth + lead + text.length <= WIDTH) return text;
  const pad = ' '.repeat(depth + 1), close = ' '.repeat(depth);
  if (!Array.isArray(value)) {
    const rows = Object.entries(value).map(([k, item]) => {
      const name = JSON.stringify(k) + ': ';
      return pad + name + compact(item, depth + 1, name.length);
    });
    return '{\n' + rows.join(',\n') + '\n' + close + '}';
  }
  const items = value.map(item => compact(item, depth + 1));
  if (items.some(item => item.includes('\n'))) return '[\n' + items.map(item => pad + item).join(',\n') + '\n' + close + ']';
  const lines = [];
  let line = '';
  for (const item of items) {
    if (line && depth + 1 + line.length + 2 + item.length > WIDTH) { lines.push(line); line = ''; }
    line += (line ? ', ' : '') + item;
  }
  lines.push(line);
  return '[\n' + lines.map(part => pad + part).join(',\n') + '\n' + close + ']';
}

const result = {
  release: '20261203-electric-seams-v1', seed: null,
  inputs_sha256: {'frame.json': digestOf(frameFile), 'collider docs/LSS/engine/lss.wasm': receipt.sha256,
    'collider docs/LSS/electric-field.js': digestOf(path.join(LSS, 'electric-field.js')),
    'collider docs/LSS/engine/module.json': digestOf(path.join(LSS, 'engine', 'module.json'))},
  collider_electric_pin: receipt.electric_pin,
  kernel_strict_terms_DV: materialTerms(kernel, 'repair', DOUBLE, VACANT),
  kernel_material_terms: {
    columns: ['operation', 'left', 'right', 'terms as [left, right, amplitude in halves, coin, collar, flux change in thirds]'],
    rows: ['repair', 'exchange'].flatMap(op => Array.from({length: 49}, (_, n) => {
      const left = Math.floor(n / 7), right = n % 7;
      return [op, left, right, materialTerms(kernel, op, left, right)
        .map(t => [t.left, t.right, t.amplitudeHalves, t.coin, t.collar, t.changeThirds])];
    }))},
  solution_spaces: summary, static_record: staticRecord,
  tables_float: {single_owner_native: singleOwner, connected_both_weak_lines_port_frame_p_at_A_q_at_B: bothLines,
    terminal_tables: Object.fromEntries(Object.entries(tables).map(([o, T]) => [o, MENU.map(word => T.get(JSON.stringify(word)))]))},
  turn_records: turnRecords, named_turn_readings: named, controls,
};
const text = compact(result) + '\n';
if (JSON.stringify(JSON.parse(text)) !== JSON.stringify(result)) throw Error('layout');
fs.writeFileSync(path.join(HERE, 'second-method.json'), text);
const {tables_float, kernel_material_terms, ...brief} = result;
console.log(compact(brief));
