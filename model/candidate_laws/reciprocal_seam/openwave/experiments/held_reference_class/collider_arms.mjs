// Second method for the closed cuts of the complete Level 2 sphere: the two declarations of the opening field on the
// Large Defect Collider.
//
// Run from the RER root, after sphere_arms.py:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/held_reference_class/collider_arms.mjs COLLIDER ARCHIVE
//
// COLLIDER is a checkout of https://github.com/muellerberndt/large-defect-collider (default: the folder
// large-defect-collider beside the RER checkout). ARCHIVE is the `observations` folder of release
// 20261203-electric-seams-v1 (RUNS.md). The script replays the primary repair of the complete Level 2 sphere with the
// Collider's native preparation and settlement, declares the balanced opening field of each arm as a breadth-first
// tree field rooted at the smallest owner, dressed with a unit circulation on one enrolled face and three face steps
// h = 1/3 (a different field from the first method, same divergence), applies every primary service and every booked
// exchange through the Collider's WASM kernel and reads every cut with the Collider's ElectricField in exact BigInt
// rationals. The helpers build, treeField, nestedBalls, boundarySeams, traceFaces and the two electric draws are copied
// from openwave/premises/fractional_endpoints/collider_replay.mjs. Every cut equals the enclosed declared charge by
// the Gauss comparison, so the agreement with sphere-arms.json (through digests) checks the field arithmetic on a
// second field under each declaration. Writes collider-arms.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = process.env.RER_ROOT || resolve(HERE, '../../../../../..');
const LDC = resolve(process.argv[2] || join(ROOT, '..', 'large-defect-collider'));
if (!process.argv[3]) throw Error('usage: collider_arms.mjs COLLIDER ARCHIVE');
const ARCHIVE = resolve(process.argv[3]);
const RELEASE = '20261203-electric-seams-v1';
const SEED = 2026120113n, LEVEL = 2, SHOT = 0n;
const CHARGE = [0, 1, 1, 1, 0, -3, -3];

const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const modules = ['docs/LSS/native-settlement.js', 'docs/LSS/electric-field.js', 'docs/LSS/engine/lss.wasm'];
const moduleDigests = Object.fromEntries(modules.map(m => [m, sha(readFileSync(join(LDC, m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(LDC, modules[0])).href);
const {ElectricField, rational} = await import(pathToFileURL(join(LDC, modules[1])).href);
const wasm = readFileSync(join(LDC, modules[2]));
if (sha(wasm) !== JSON.parse(readFileSync(join(LDC, 'docs/LSS/engine/module.json'))).sha256) throw Error('WASM differs from its receipt');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const method1 = JSON.parse(readFileSync(join(HERE, 'sphere-arms.json')));

const le64 = x => { const b = Buffer.alloc(8); b.writeBigUInt64LE(BigInt(x)); return b; };
const draw = (domain, seed, shot, a, b) => createHash('sha256').update(Buffer.concat([Buffer.from(domain + '\0', 'latin1'), le64(seed), le64(shot), le64(a), le64(b)])).digest()[0];
function singleLabel(seed, shot, key) { for (let trial = 0; ; trial++) { const byte = draw('reciprocal-seam-electric-stock', seed, shot, key, trial); if (byte < 255) return 1 + byte % 5; } }
const strictOutcome = (seed, shot, a, b) => (draw('reciprocal-seam-electric', seed, shot, Math.min(a, b), Math.max(a, b)) & 1) ^ (a > b ? 1 : 0);
const add = (a, b) => rational(a.n * b.d + b.n * a.d, a.d * b.d);
const whole = r => { if (r.d !== 1n) throw Error('a closed cut reads a non-integer number of thirds'); return Number(r.n); };
const mod3 = x => ((x % 3) + 3) % 3;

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

const g = build(LEVEL, SHOT);
const rowsFile = readFileSync(join(ARCHIVE, `level${LEVEL}/material/rows.u8`));
const elFile = readFileSync(join(ARCHIVE, `level${LEVEL}/material/electric.i8`));
const manifestBytes = readFileSync(join(ARCHIVE, `level${LEVEL}/manifest.json`));
const el = new Int8Array(elFile.buffer, elFile.byteOffset, elFile.length);
let rowMismatch = 0, chargeMismatch = 0;
for (let v = 0; v < g.n; v++) {
  if (rowsFile[48 * v] !== g.rows.home[v] || rowsFile[48 * v + 1] !== g.rows.load[v]) rowMismatch++;
  for (let s = 0; s < 3; s++) if (rowsFile[48 * v + 4 + s] !== g.rows.words[3 * v + s]) rowMismatch++;
  if (el[8 * v + 5] !== CHARGE[g.label0[v]]) chargeMismatch++;
}
const faces = traceFaces(g);
const homes = [...Array(g.n).keys()].filter(v => g.rows.home[v] === 1);
const strictPairs = g.seams.filter(s => s[4] === 1).map(([a, , b]) => [a, b]);
// booked sibling exchanges: the terminal reservation is read from the archived rows (bytes 22 and 23)
const bookings = []; for (let a = 0; a < g.n; a++) if (rowsFile[48 * a + 22] === 1) bookings.push([a, g.peers[3 * a + rowsFile[48 * a + 23]]]);

function openArm(arm, placement, planted = null) {
  const reference = Array.from({length: g.n}, (_, v) => arm === 'C' && g.rows.home[v] === 1 ? -CHARGE[g.label0[v]] : 0);
  const rho = reference.map((r, v) => r + CHARGE[g.label0[v]]);
  let ext = new Array(g.n).fill(0);
  if (placement === 'home') ext = rho.map(x => -x);
  else for (const m of g.comps) if (m.length > 1) { const Q = m.reduce((s, v) => s + rho[v], 0); if (Q) ext[placement === 'smallest' ? m[0] : m[m.length - 1]] = -Q; }
  if (planted) for (const [v, x] of planted) ext[v] += x;
  const field = new ElectricField(g.seams.map(([a, , b]) => [a, b]), faces, treeField(g, rho.map((q, v) => q + ext[v])));
  // divergence-free dressing, declared with the opening field: a unit circulation on one face, three face steps
  const f0 = faces[0]; for (let i = 0; i < f0.length; i++) { const u = f0[i], w = f0[(i + 1) % f0.length]; field.write(u, w, add(field.read(u, w), rational(1))); }
  for (let k = 0; k < 3; k++) field.step(rational(1, 3));
  let nonInteger = 0; for (const x of field.seams.values()) if (x.d !== 1n) nonInteger++;
  const stocks = new Map(); for (let v = 0; v < g.n; v++) stocks.set(BigInt(v), g.label0[v]);
  for (const [a, , b, , st] of g.seams) if (st === 1) { const r = field.compare(kernel, 'repair', stocks, a, b, strictOutcome(SEED, SHOT, a, b) ? 0 : 1); if (r.term.coin === null) throw Error('strict term expected'); }
  for (const [a, , b, , st] of g.seams) if (st !== 1) { const r = field.compare(kernel, 'repair', stocks, a, b, 0); if (r.term.coin !== null || r.term.changeThirds !== 0) throw Error('quiet service wrote'); }
  const fixed = reference.map((r, v) => r + ext[v]);
  const cut = v => whole(field.enclosed([BigInt(v)]));
  const stock = v => CHARGE[stocks.get(BigInt(v))];
  const exchange = (a, b) => {
    const rec = [[cut(a), cut(b)]];
    for (let k = 0; k < 2; k++) {
      field.compare(kernel, 'exchange', stocks, a, b, 0);
      if (cut(a) !== stock(a) + fixed[a] || cut(b) !== stock(b) + fixed[b]) throw Error('cut differs from enclosed charge');
      rec.push([cut(a), cut(b)]);
    }
    return rec;
  };
  return {field, stocks, ext, fixed, cut, stock, exchange, nonInteger};
}

function patterns(list) {
  let mixed = 0, c = 0, u = 0, fractionalDuring = 0;
  for (const [, , qa, qb, rec] of list) {
    if (rec[1].some(x => mod3(x))) fractionalDuring++;
    if (!((qa === 1 && qb === 0) || (qa === 0 && qb === 1))) continue;
    mixed++;
    const [col, neu] = qa === 1 ? [0, 1] : [1, 0];
    const seq = rec.map(s => mod3(s[col]) + '' + mod3(s[neu])).join(',');
    if (seq === '00,21,00') c++;
    if (seq === '10,01,10') u++;
  }
  return {exchanges: list.length, colour_with_neutral: mixed, class_pattern_C: c, class_pattern_U: u, fractional_home_cut_during: fractionalDuring};
}

function readArm(arm, placement) {
  const A = openArm(arm, placement);
  let settledMismatch = 0; for (let v = 0; v < g.n; v++) if (el[8 * v + 6] !== A.stock(v)) settledMismatch++;
  const cuts = Array.from({length: g.n}, (_, v) => A.cut(v));
  let gaussMismatch = 0; cuts.forEach((x, v) => { if (x !== A.stock(v) + A.fixed[v]) gaussMismatch++; });
  let canon = '', nestedCuts = 0, nestedNonzero = 0;
  for (const [a, b] of strictPairs) nestedBalls([a, b], g, g.comps[g.comp[a]]).forEach((ball, r) => {
    if (!boundarySeams(ball, g)) return;
    const x = whole(A.field.enclosed([...ball].map(BigInt)));
    canon += `${a},${b},${r},${x};`; nestedCuts++; if (mod3(x)) nestedNonzero++;
  });
  const native = [], nativeCanon = [];
  for (const [a, b] of bookings) { const qa = A.stock(a), qb = A.stock(b), rec = A.exchange(a, b); native.push([a, b, qa, qb, rec]); nativeCanon.push(`${a},${b}:${rec.flat().join(',')};`); }
  const comm = [], commCanon = [];
  for (const v of homes) {
    if (CHARGE[A.stocks.get(BigInt(v))] !== 1) continue;
    let choice = -1;
    for (let s = 0; s < 3 && choice < 0; s++) {
      if (g.rows.words[3 * v + s] >> 4 === 3) continue;
      const b = g.peers[3 * v + s];
      if (g.rows.load[b] === 0 || (g.rows.home[b] === 1 && CHARGE[A.stocks.get(BigInt(b))] === 0)) choice = b;
    }
    if (choice < 0) continue;
    const qa = A.stock(v), qb = A.stock(choice), rec = A.exchange(v, choice);
    comm.push([v, choice, qa, qb, rec]); commCanon.push(`${v},${choice}:${rec.flat().join(',')};`);
  }
  const m1 = method1.shot0[`${arm}_${placement}`];
  const digests = {owner_cuts: sha(cuts.map((x, v) => `${v}:${x};`).join('')), nested: sha(canon), native_bookings: sha(nativeCanon.join('')), commissioned_exchanges: sha(commCanon.join(''))};
  return {arm, placement, opening_field_seams_non_integer: A.nonInteger, settled_charge_vs_archive_mismatches: settledMismatch,
    cut_minus_enclosed_charge_mismatches: gaussMismatch,
    load_one_homes: homes.length, load_one_homes_with_fractional_cut_before_any_booking: homes.filter(v => mod3(cuts[v])).length,
    nested_cuts: nestedCuts, nested_cuts_with_nonzero_class: nestedNonzero,
    native_bookings: patterns(native), commissioned_exchanges: patterns(comm), digests,
    equal_first_method: {owner_cuts: digests.owner_cuts === m1.owner_cuts_digest, nested: digests.nested === m1.nested_digest,
      native_bookings: digests.native_bookings === m1.native_bookings_digest, commissioned_exchanges: digests.commissioned_exchanges === m1.commissioned_exchanges_digest}};
}

function plantedControl() {
  const giant = g.comps.reduce((m, c) => c.length > m.length ? c : m);
  const p = giant[Math.floor(giant.length / 2)];
  const dist = new Map([[p, 0]]), q = [p]; for (let h = 0; h < q.length; h++) for (const y of g.adj[q[h]]) if (!dist.has(y)) { dist.set(y, dist.get(q[h]) + 1); q.push(y); }
  const partner = Math.min(...[...dist].filter(([, d]) => d === 2).map(([v]) => v));
  const A = openArm('C', 'smallest', [[p, 1], [partner, -1]]);
  const seqOf = centre => nestedBalls([centre], g, giant).filter(b => boundarySeams(b, g)).slice(0, 8).map(b => mod3(whole(A.field.enclosed([...b].map(BigInt)))));
  const fractional = [...Array(g.n).keys()].filter(v => mod3(A.cut(v)) !== 0);
  return {planted_plus_third_at: p, planted_minus_third_at: partner, owners_with_fractional_cut: fractional,
    class_sequence_around_the_plus_end: seqOf(p), class_sequence_around_the_minus_end: seqOf(partner)};
}

const arms = [['U', 'smallest'], ['U', 'largest'], ['C', 'smallest'], ['C', 'largest'], ['C', 'home']].map(([a, p]) => readArm(a, p));
const planted = plantedControl();
const p1 = method1.control_planted_pair;
const digestChecks = arms.flatMap(r => Object.values(r.equal_first_method));
const report = {release: RELEASE, seed: SEED.toString(), level: LEVEL, electric_shot: Number(SHOT),
  inputs: {run_manifest_sha256: sha(manifestBytes), rows_u8_sha256: sha(rowsFile), electric_i8_sha256: sha(elFile),
    first_method_sphere_arms_json_sha256: sha(readFileSync(join(HERE, 'sphere-arms.json')))},
  collider_modules_sha256: moduleDigests,
  owners: g.n, enrolled_seams: g.seams.length, strict_births: strictPairs.length, faces_fully_enrolled: faces.length, native_bookings: bookings.length,
  replay_vs_archive_rows_mismatches: rowMismatch, initial_charge_vs_archive_mismatches: chargeMismatch,
  digests_equal_to_the_first_method: digestChecks.filter(Boolean).length, digests_compared: digestChecks.length,
  arms, control_planted_pair: planted,
  planted_pair_equal_first_method: JSON.stringify(planted.owners_with_fractional_cut) === JSON.stringify(p1.owners_with_fractional_cut)
    && JSON.stringify(planted.class_sequence_around_the_plus_end) === JSON.stringify(p1.class_sequence_around_the_plus_end)
    && JSON.stringify(planted.class_sequence_around_the_minus_end) === JSON.stringify(p1.class_sequence_around_the_minus_end)};
// Indented JSON with every array of numbers on one line.
const compact = x => JSON.stringify(x, null, 1).replace(/\[[-\d.,\s]+\]/g, m => m.replace(/\s+/g, '')) + '\n';
writeFileSync(join(HERE, 'collider-arms.json'), compact(report));
console.log(`replay mismatches rows ${rowMismatch}, charges ${chargeMismatch}; faces ${faces.length}`);
for (const r of arms) console.log(`${r.arm}_${r.placement}: homes fractional before ${r.load_one_homes_with_fractional_cut_before_any_booking}/${r.load_one_homes}; nested nonzero ${r.nested_cuts_with_nonzero_class}/${r.nested_cuts}; native ${JSON.stringify(r.native_bookings)}; commissioned ${JSON.stringify(r.commissioned_exchanges)}; non-integer seams ${r.opening_field_seams_non_integer}; equal first method ${JSON.stringify(r.equal_first_method)}`);
console.log('planted', JSON.stringify(planted), 'equal first method', report.planted_pair_equal_first_method);
console.log(`digests equal to the first method: ${report.digests_equal_to_the_first_method} of ${report.digests_compared}`);
