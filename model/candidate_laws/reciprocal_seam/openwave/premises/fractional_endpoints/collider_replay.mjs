// Second method: the nested-cut census on the Large Defect Collider.
//
// Run from the RER root, after cut_census.py:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/fractional_endpoints/collider_replay.mjs COLLIDER ARCHIVE
//
// COLLIDER is a checkout of https://github.com/muellerberndt/large-defect-collider (default: the folder
// large-defect-collider beside the RER checkout). ARCHIVE is the `observations` folder of release
// 20261203-electric-seams-v1 (see RUNS.md). The script replays the primary repair with the Collider's native
// preparation and settlement, applies every strict and quiet service through the Collider's WASM kernel
// (src/electric.rs), re-implements the two electric draws of coupled/electric_run.cpp, opens a spanning-tree field
// with the declared divergence (a different field from the first method) and reads every nested cut with the
// Collider's ElectricField in exact BigInt rationals. It checks the replay against rows.u8 and electric.i8, compares
// every cut reading with cut-census.json through its digest, runs the two summation controls with exact face steps
// h = 1/3, and counts class changes over electric shots 0 to 63. Writes collider-replay.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = process.env.RER_ROOT || resolve(HERE, '../../../../../..');
const LDC = resolve(process.argv[2] || join(ROOT, '..', 'large-defect-collider'));
if (!process.argv[3]) throw Error('usage: collider_replay.mjs COLLIDER ARCHIVE');
const ARCHIVE = resolve(process.argv[3]);
const RELEASE = '20261203-electric-seams-v1';
const SEED = 2026120113n;
const CHARGE = [0, 1, 1, 1, 0, -3, -3];

const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const modules = ['docs/LSS/native-settlement.js', 'docs/LSS/electric-field.js', 'docs/LSS/engine/lss.wasm'];
const moduleDigests = Object.fromEntries(modules.map(m => [m, sha(readFileSync(join(LDC, m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(LDC, modules[0])).href);
const {ElectricField, rational} = await import(pathToFileURL(join(LDC, modules[1])).href);
const wasm = readFileSync(join(LDC, modules[2]));
if (sha(wasm) !== JSON.parse(readFileSync(join(LDC, 'docs/LSS/engine/module.json'))).sha256) throw Error('WASM differs from its receipt');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const method1 = JSON.parse(readFileSync(join(HERE, 'cut-census.json')));

const le64 = x => { const b = Buffer.alloc(8); b.writeBigUInt64LE(BigInt(x)); return b; };
const draw = (domain, seed, shot, a, b) => createHash('sha256').update(Buffer.concat([Buffer.from(domain + '\0', 'latin1'), le64(seed), le64(shot), le64(a), le64(b)])).digest()[0];
// electric_run.cpp single_charge: label 1 + byte % 5 (1, 2, 3 colour; 4 upper weak; 5 lower weak)
function singleLabel(seed, shot, key) { for (let trial = 0; ; trial++) { const byte = draw('reciprocal-seam-electric-stock', seed, shot, key, trial); if (byte < 255) return 1 + byte % 5; } }
// electric_run.cpp strict outcome for owner a facing b: 1 gives upper weak (label 4), 0 lower weak (label 5)
const strictOutcome = (seed, shot, a, b) => (draw('reciprocal-seam-electric', seed, shot, Math.min(a, b), Math.max(a, b)) & 1) ^ (a > b ? 1 : 0);

const add = (a, b) => rational(a.n * b.d + b.n * a.d, a.d * b.d);
const isWhole3 = r => r.d === 1n && r.n % 3n === 0n;
const mod3 = r => { if (r.d !== 1n) throw Error('non-integer cut'); return Number(((r.n % 3n) + 3n) % 3n); };

function build(level, shot) {
  const region = nativeRegion({level, seed: SEED.toString()});
  const rows = settle(region);
  const n = region.owners, peers = region.peers, back = region.back;
  const seams = [];
  for (let a = 0; a < n; a++) for (let s = 0; s < 3; s++) { const b = peers[3 * a + s]; const st = rows.words[3 * a + s] >> 4; if (a < b && st !== 3) seams.push([a, s, b, back[3 * a + s], st]); }
  const adj = Array.from({length: n}, () => []); for (const [a, , b] of seams) { adj[a].push(b); adj[b].push(a); }
  const comp = new Int32Array(n).fill(-1), comps = [];
  for (let v = 0; v < n; v++) { if (comp[v] >= 0) continue; const id = comps.length, m = [v]; comp[v] = id; for (let h = 0; h < m.length; h++) for (const y of adj[m[h]]) if (comp[y] < 0) { comp[y] = id; m.push(y); } comps.push(m.sort((x, y) => x - y)); }
  const label0 = new Uint8Array(n);
  for (let v = 0; v < n; v++) label0[v] = rows.home[v] === 0 ? 0 : rows.home[v] === 2 ? 6 : singleLabel(SEED, shot, v);
  return {region, rows, n, peers, back, seams, adj, comp, comps, label0};
}

// Spanning-tree opening field: the outward flux from each owner to its BFS parent equals the charge of its subtree.
function treeField(g, rho) {
  const init = [];
  for (const m of g.comps) {
    if (m.length < 2) continue;
    const root = m[0], parent = new Map([[root, -1]]), order = [root];
    for (let h = 0; h < order.length; h++) for (const y of g.adj[order[h]]) if (!parent.has(y)) { parent.set(y, order[h]); order.push(y); }
    const sub = new Map(order.map(v => [v, BigInt(rho[v])]));
    for (let i = order.length - 1; i > 0; i--) { const v = order[i], p = parent.get(v); init.push([v, p, rational(sub.get(v))]); sub.set(p, sub.get(p) + sub.get(v)); }
    if (sub.get(root) !== 0n) throw Error('unbalanced component');
  }
  return init;
}

function nestedBalls(centre, g, members) {
  const ball = new Set(centre), layers = [new Set(ball)]; let frontier = [...centre];
  while (ball.size < members.length) {
    const nxt = []; for (const x of frontier) for (const y of g.adj[x]) if (!ball.has(y)) { ball.add(y); nxt.push(y); }
    if (!nxt.length) break; frontier = nxt; layers.push(new Set(ball));
  }
  return layers;
}
const boundarySeams = (ball, g) => g.seams.filter(([a, , b]) => ball.has(a) !== ball.has(b)).length;

function primaryField(g, shot, init, labels) {
  const field = new ElectricField(g.seams.map(([a, , b]) => [a, b]), [], init);
  const stocks = new Map(); for (let v = 0; v < g.n; v++) stocks.set(BigInt(v), labels[v]);
  // Strict services first; every quiet service then meets settled labels. An owner takes part in at most one strict
  // write, so this order gives the same records as the ballot order of the law.
  for (const [a, , b, , st] of g.seams) if (st === 1) {
    const r = field.compare(kernel, 'repair', stocks, a, b, strictOutcome(SEED, shot, a, b) ? 0 : 1);
    if (r.term.coin === null) throw Error('strict term expected');
  }
  for (const [a, , b, , st] of g.seams) if (st !== 1) {
    const r = field.compare(kernel, 'repair', stocks, a, b, 0);
    if (r.term.coin !== null || r.term.changeThirds !== 0) throw Error('quiet service wrote');
  }
  return {field, stocks};
}

// Faces of the owner graph: leave through slot s, arrive at back slot t, leave the peer through (t + 1) % 3.
function traceFaces(g) {
  const seen = new Set(), faces = [];
  for (let a = 0; a < g.n; a++) for (let s = 0; s < 3; s++) {
    if (seen.has(3 * a + s)) continue; const cyc = []; let x = a, sl = s;
    while (!seen.has(3 * x + sl)) { seen.add(3 * x + sl); cyc.push(x); const y = g.peers[3 * x + sl], t = g.back[3 * x + sl]; x = y; sl = (t + 1) % 3; }
    faces.push(cyc);
  }
  const enrolledSet = new Set(g.seams.map(([a, , b]) => a + '_' + b));
  return faces.filter(f => f.every((u, i) => { const w = f[(i + 1) % f.length]; return enrolledSet.has(Math.min(u, w) + '_' + Math.max(u, w)); }));
}

function censusLevel(level) {
  const shot = 0n, g = build(level, shot);
  const rowsFile = readFileSync(join(ARCHIVE, `level${level}/material/rows.u8`));
  const elFile = readFileSync(join(ARCHIVE, `level${level}/material/electric.i8`));
  const el = new Int8Array(elFile.buffer, elFile.byteOffset, elFile.length);
  let rowMismatch = 0, chargeMismatch = 0, settledMismatch = 0;
  for (let v = 0; v < g.n; v++) {
    if (rowsFile[48 * v] !== g.rows.home[v] || rowsFile[48 * v + 1] !== g.rows.load[v]) rowMismatch++;
    for (let s = 0; s < 3; s++) if (rowsFile[48 * v + 4 + s] !== g.rows.words[3 * v + s]) rowMismatch++;
    if (el[8 * v + 5] !== CHARGE[g.label0[v]]) chargeMismatch++;
  }
  const rho0 = Array.from(g.label0, l => CHARGE[l]);
  // R1: compensating charge at the smallest owner of every component with a nonzero total
  const ext = new Array(g.n).fill(0);
  for (const m of g.comps) if (m.length > 1) { const Q = m.reduce((s, v) => s + rho0[v], 0); if (Q) ext[m[0]] = -Q; }
  const R1 = primaryField(g, shot, treeField(g, rho0.map((q, v) => q + ext[v])), g.label0);
  const R0 = primaryField(g, shot, [], g.label0);
  for (let v = 0; v < g.n; v++) if (el[8 * v + 6] !== CHARGE[R1.stocks.get(BigInt(v))]) settledMismatch++;
  const strictPairs = g.seams.filter(s => s[4] === 1).map(([a, , b]) => [a, b]);
  let canon = '', cuts = 0, r0whole = 0; const cls = [0, 0, 0];
  for (const [a, b] of strictPairs) nestedBalls([a, b], g, g.comps[g.comp[a]]).forEach((ball, r) => {
    if (!boundarySeams(ball, g)) return;
    const region = [...ball].map(BigInt);
    const x1 = R1.field.enclosed(region), x0 = R0.field.enclosed(region);
    if (x1.d !== 1n || x0.d !== 1n) throw Error('non-integer cut reading');
    canon += `${a},${b},${r},${x1.n},${x0.n};`; cuts++; r0whole += isWhole3(x0); cls[mod3(x1)]++;
  });
  const digest = sha(canon), m1 = method1.levels[String(level)].census_shot0;
  // Control (a): colour-free background, tree field, a +e/3 circulation on one enrolled face, three face steps h = 1/3
  const faces = traceFaces(g);
  const rhoCF = Array.from(R1.stocks.values(), l => CHARGE[l] === 1 ? 0 : CHARGE[l]);
  const extCF = new Array(g.n).fill(0); for (const m of g.comps) if (m.length > 1) { const Q = m.reduce((s, v) => s + rhoCF[v], 0); if (Q) extCF[m[0]] = -Q; }
  const fa = new ElectricField(g.seams.map(([a, , b]) => [a, b]), faces, treeField(g, rhoCF.map((q, v) => q + extCF[v])));
  const f0 = faces[0]; for (let i = 0; i < f0.length; i++) { const u = f0[i], w = f0[(i + 1) % f0.length]; fa.write(u, w, add(fa.read(u, w), rational(1))); }
  for (let k = 0; k < 3; k++) fa.step(rational(1, 3));
  let seamsNonInteger = 0; for (const x of fa.seams.values()) if (x.d !== 1n) seamsNonInteger++;
  let aCuts = 0, aWhole = 0;
  const giant = g.comps.reduce((m, c) => c.length > m.length ? c : m);
  for (const centre of giant.filter((_, i) => i % Math.max(1, Math.floor(giant.length / 40)) === 0))
    for (const ball of nestedBalls([centre], g, giant)) { if (!boundarySeams(ball, g)) continue; aCuts++; aWhole += isWhole3(fa.enclosed([...ball].map(BigInt))); }
  // Control (b): planted +e/3 at p and -e/3 two hops away on the colour-free background, exact tree field, three face steps
  const p = giant[Math.floor(giant.length / 2)];
  const dist = new Map([[p, 0]]), q = [p]; for (let h = 0; h < q.length; h++) for (const y of g.adj[q[h]]) if (!dist.has(y)) { dist.set(y, dist.get(q[h]) + 1); q.push(y); }
  const partner = Math.min(...[...dist].filter(([, d]) => d === 2).map(([v]) => v));
  const fb = new ElectricField(g.seams.map(([a, , b]) => [a, b]), faces, treeField(g, rhoCF.map((x, v) => x + extCF[v] + (v === p ? 1 : 0) - (v === partner ? 1 : 0))));
  for (let k = 0; k < 3; k++) fb.step(rational(1, 3));
  const seqOf = centre => nestedBalls([centre], g, giant).filter(b => boundarySeams(b, g)).slice(0, 8).map(b => mod3(fb.enclosed([...b].map(BigInt))));
  const fractionalOwners = giant.filter(v => g.adj[v].length && mod3(fb.enclosed([BigInt(v)])) !== 0);
  // Shots 0 to 63: exact Gauss census of class changes under primary repair
  let shotCuts = 0, shotChanged = 0; const colours = [], giantTotals = [];
  for (let sh = 0n; sh < 64n; sh++) {
    const lab = Array.from({length: g.n}, (_, v) => g.rows.home[v] === 0 ? 0 : g.rows.home[v] === 2 ? 6 : singleLabel(SEED, sh, v));
    const q0 = lab.map(l => CHARGE[l]), q1 = q0.slice();
    for (const [a, , b, , st] of g.seams) if (st === 1) { const oa = strictOutcome(SEED, sh, a, b); q1[a] = oa ? 0 : -3; q1[b] = oa ? -3 : 0; }
    for (const [a, b] of strictPairs) for (const ball of nestedBalls([a, b], g, g.comps[g.comp[a]])) {
      if (!boundarySeams(ball, g)) continue; let s0 = 0, s1 = 0; for (const v of ball) { s0 += q0[v]; s1 += q1[v]; } shotCuts++;
      if (((s1 - s0) % 3 + 3) % 3) shotChanged++;
    }
    colours.push(lab.filter(l => l >= 1 && l <= 3).length);
    if (sh < 2n) giantTotals.push(giant.reduce((s, v) => s + q0[v], 0));
  }
  return {level, inputs: {rows_u8_sha256: sha(rowsFile), electric_i8_sha256: sha(elFile)},
    owners: g.n, enrolled_seams: g.seams.length, strict_births: strictPairs.length,
    replay_vs_archive_rows_mismatches: rowMismatch, initial_charge_vs_archive_mismatches: chargeMismatch,
    settled_charge_vs_archive_mismatches: settledMismatch, faces_fully_enrolled: faces.length,
    nested_pair_cuts: cuts, cuts_digest: digest, cuts_equal_first_method: digest === m1.cuts_digest && cuts === m1.nested_pair_cuts,
    R0_whole_unit_cuts: r0whole, R1_class_mod3: cls,
    control_a: {face_step_h: '1/3', face_steps: 3, seams_non_integer_after_circulation_and_three_face_steps: seamsNonInteger, seams: g.seams.length, nested_cuts: aCuts, whole_unit_cuts: aWhole},
    control_b: {endpoint: p, partner, endpoint_sequence: seqOf(p), partner_sequence: seqOf(partner), owners_with_fractional_one_owner_cut: fractionalOwners},
    shots_0_63: {cuts: shotCuts, cuts_whose_class_changed: shotChanged, colour_read_outcomes_min_max: [Math.min(...colours), Math.max(...colours)],
      giant_component_total_thirds_shots_0_1: giantTotals}};
}

const report = {release: RELEASE, seed: SEED.toString(), collider_modules_sha256: moduleDigests, levels: [censusLevel(2), censusLevel(3)]};
writeFileSync(join(HERE, 'collider-replay.json'), JSON.stringify(report, null, 1) + '\n');
for (const l of report.levels) console.log(`Level ${l.level}: replay mismatches ${l.replay_vs_archive_rows_mismatches}/${l.initial_charge_vs_archive_mismatches}/${l.settled_charge_vs_archive_mismatches}, ${l.nested_pair_cuts} cuts equal first method: ${l.cuts_equal_first_method}, shots 0-63 class changes ${l.shots_0_63.cuts_whose_class_changed}/${l.shots_0_63.cuts}`);
