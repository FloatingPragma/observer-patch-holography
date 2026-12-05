// Method B of the test "one body or a relay" (row 02, Step 1), with the Large Defect Collider only.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/one_body_or_relay/reunion_collider.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// * Rebuilds the complete Level 1 sphere of the registered seed from the collider's native preparation
//   (docs/LSS/native-preparation.js, native-settlement.js) and checks an own replay of the primary pass against the
//   collider's registered `settle` on every owner and field.
// * Launches: every owner and sign for which the home load plus the sign is 0, 1 or 2 (136 on Level 1).
// * Carries ONE global state vector per replica through the pass. Every service is evaluated with the compiled
//   kernel docs/LSS/engine/lss.wasm (Repair, Exchange), with no shortcut for quiet services. The tagged stock is
//   the sum over the five codes of |code>|reference>; the other load-one home stocks sit at sharp codes (their
//   references are never read, so the registered Choi stocks enter as an equal mixture of sharp codes; five uniform
//   and three seeded assignments are run and have to agree).
// * Readers M and L, controls C1, C2 and C3 as in reunion_python.py, with which this file shares no code.
// Amplitudes are integers over a common power of two; probabilities are exact ratios of BigInt sums.
// Writes reunion-collider.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const RELEASE = '20261203-electric-seams-v1', SEED = '2026120113', LEVEL = 1;
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const ENGINE = join(COLLIDER, 'docs/LSS/engine');
const wasm = readFileSync(join(ENGINE, 'lss.wasm'));
const receipt = JSON.parse(readFileSync(join(ENGINE, 'module.json'), 'utf8'));
if (sha(wasm) !== receipt.sha256) throw Error('Kernel digest differs from its receipt');
const modules = ['native-settlement.js', 'native-preparation.js', 'whole-sphere.js', 'sphere-frame.js', 'causal-set.js'];
const moduleDigests = Object.fromEntries(modules.map(m => [m, sha(readFileSync(join(COLLIDER, 'docs/LSS', m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(COLLIDER, 'docs/LSS/native-settlement.js')).href);
const {ballot, homeLoad, offers} = await import(pathToFileURL(join(COLLIDER, 'docs/LSS/native-preparation.js')).href);
const K = (await WebAssembly.instantiate(wasm)).instance.exports;
if (K.electric_abi_version() !== 1) throw Error('ABI');
const REPAIR = 0, EXCHANGE = 1;
const LOAD = [0, 1, 1, 1, 1, 1, 2], Q3 = [0, 1, 1, 1, 0, -3, -3], CODES = [1, 2, 3, 4, 5];
for (let s = 0; s < 7; s++) if (K.electric_charge_thirds(s) !== Q3[s]) throw Error('charge table');

// ---------------------------------------------------------------- preparation and order, from the seed
const region = nativeRegion({level: LEVEL});
if (region.seed.toString() !== SEED) throw Error('seed');
const N = region.owners, peer = (i, s) => region.peers[3 * i + s], backSlot = (i, s) => region.back[3 * i + s];
const votes = Array.from({length: N}, (_, i) => ballot(region.seed, region.keys[i]));
const HOME = Array.from({length: N}, (_, i) => homeLoad(region.seed, region.keys[i]));
const OFFER = Array.from({length: N}, (_, i) => offers(region.seed, region.keys[i]));
const order = Array.from({length: N}, (_, i) => i).sort((a, b) => votes[a] > votes[b] ? -1 : 1);
const schedule = [];
for (const a of order) {
  const slots = [0, 1, 2].sort((i, j) => votes[peer(a, i)] > votes[peer(a, j)] ? -1 : 1);
  for (const s of slots) { const b = peer(a, s); if (votes[a] > votes[b]) schedule.push([a, s, b, backSlot(a, s)]); }
}
const enrolledAt = (a, s, b, t) => Boolean(OFFER[a] >> s & 1) && Boolean(OFFER[b] >> t & 1);
const seamIndex = new Map(), seams = [];
for (let i = 0; i < N; i++) for (let s = 0; s < 3; s++) {
  const j = peer(i, s);
  if (i < j && enrolledAt(i, s, j, backSlot(i, s))) { seamIndex.set(i + ',' + j, seams.length); seams.push([i, j]); }
}
const seamOf = (a, b) => seamIndex.get(a < b ? a + ',' + b : b + ',' + a);

// Sharp loads through one pass, written here independently of the collider's `settle`.
function sharpPass(home, law = 'native') {
  const load = home.slice(), last = new Array(N).fill(0), words = new Array(3 * N).fill(255), ranks = new Array(3 * N).fill(65535);
  const formed = home.map(v => v === 1 ? 1 : 0), partner = new Array(N).fill(255), receipts = [], history = [];
  for (const [a, s, b, t] of schedule) {
    const before = load[a], other = load[b];
    let status = 0, rank = 0;
    if (!enrolledAt(a, s, b, t)) { status = 3; ranks[3 * a + s] = ranks[3 * b + t] = 0; }
    else {
      const foot = [a, b, peer(a, 0), peer(a, 1), peer(a, 2), peer(b, 0), peer(b, 1), peer(b, 2)];
      rank = 1 + Math.max(...foot.map(p => last[p]));
      for (const p of foot) last[p] = rank;
      ranks[3 * a + s] = ranks[3 * b + t] = rank;
      if (before + other === 2 && before !== other) { status = 1; load[a] = load[b] = 1; formed[a] = formed[b] = 2; partner[a] = s; partner[b] = t; }
      else if (law === 'exchange') { load[a] = other; load[b] = before; }
    }
    words[3 * a + s] = before | other << 2 | status << 4; words[3 * b + t] = other | before << 2 | status << 4;
    receipts.push({a, b, status, rank}); history.push(load.slice());
  }
  return {load, words, ranks, formed, partner, receipts, history};
}
const registered = sharpPass(HOME);
const official = settle(region);
let settleMismatch = 0;
for (let i = 0; i < N; i++) {
  settleMismatch += (official.home[i] !== HOME[i]) + (official.load[i] !== registered.load[i]) + (official.formed[i] !== registered.formed[i])
    + (official.partner[i] !== registered.partner[i]) + (official.offered[i] !== OFFER[i]);
  for (let s = 0; s < 3; s++) settleMismatch += (official.words[3 * i + s] !== registered.words[3 * i + s]) + (official.ranks[3 * i + s] !== registered.ranks[3 * i + s]);
}

// ---------------------------------------------------------------- one global state vector
// A term: ports (labels of the 80 owners), ref (label of the launch owner's reference), flux (per enrolled seam,
// outward from the lower owner, thirds of e), collar (per seam, 0 blank or 1 + coin + 2 [contrast > 0]),
// extra (registers of a planted stock), amp (BigInt numerator over a common power of two).
const clone = t => ({ports: t.ports.slice(), ref: t.ref, flux: t.flux.slice(), collar: t.collar.slice(), extra: t.extra, amp: t.amp});
function prepare(home, tagged, codeOf) {
  const base = {ports: new Array(N), ref: 0, flux: new Array(seams.length).fill(0), collar: new Array(seams.length).fill(0), extra: '', amp: 1n};
  for (let i = 0; i < N; i++) base.ports[i] = home[i] === 0 ? 0 : home[i] === 2 ? 6 : i === tagged ? -1 : codeOf(i);
  return CODES.map(c => { const t = clone(base); t.ports[tagged] = c; t.ref = c; return t; });
}
// Apply one kernel operation on the seam (a, b) to every term. `pick` chooses the operation from the two labels.
// The kernel maps distinct inputs to distinct outputs, so no two terms can meet; `distinct` checks it after a pass.
function apply(state, a, b, pick) {
  const e = seamOf(a, b), sign = a < b ? 1 : -1, out = [];
  for (const t of state) {
    const l = t.ports[a], r = t.ports[b], op = pick(l, r), n = K.electric_term_count(op, l, r);
    let weight = 0;
    for (let k = 0; k < n; k++) {
      const f = i => K.electric_term_value(op, l, r, k, i);
      const u = k === n - 1 ? t : clone(t), halves = f(2), collar = f(4);
      weight += halves * halves;
      u.ports[a] = f(0); u.ports[b] = f(1); u.flux[e] += sign * f(5); u.amp *= BigInt(halves);
      if (collar !== 0) { if (u.collar[e]) throw Error('second strict write on one seam'); u.collar[e] = 1 + f(3) + (collar > 0 ? 2 : 0); }
      out.push(u);
    }
    if (weight !== 4) throw Error('kernel probabilities do not sum to one');
  }
  return out;
}
// Keys over the registers on which the terms of a state differ (all other registers are common factors).
function varying(state, alsoFlux = []) {
  const first = state[0], ports = [], flux = new Set(alsoFlux), collar = [];
  for (let i = 0; i < N; i++) if (state.some(t => t.ports[i] !== first.ports[i])) ports.push(i);
  for (let e = 0; e < seams.length; e++) {
    if (state.some(t => t.flux[e] !== first.flux[e])) flux.add(e);
    if (state.some(t => t.collar[e] !== first.collar[e])) collar.push(e);
  }
  return {ports, flux: [...flux], collar};
}
const keyWith = (v, t, skip, withRef) => v.ports.map(i => i === skip ? '_' : t.ports[i]).join('') + '|' + (withRef ? t.ref : '_') + '|'
  + v.flux.map(e => t.flux[e]).join(',') + '|' + v.collar.map(e => t.collar[e]).join('') + '|' + t.extra;
function distinct(state) {
  const v = varying(state), seen = new Set();
  for (const t of state) { const k = keyWith(v, t, -1, true); if (seen.has(k) || t.amp === 0n) throw Error('terms met or vanished'); seen.add(k); }
}
const native = () => REPAIR, booked = () => EXCHANGE;
const changed = (l, r) => K.electric_term_count(REPAIR, l, r) === 4 ? REPAIR : EXCHANGE;
function pass(home, tagged, codeOf, pick) {
  let state = prepare(home, tagged, codeOf), here = tagged;
  const flags = [], walk = [];
  for (const [a, s, b, t] of schedule) {
    if (!enrolledAt(a, s, b, t)) { flags.push(3); continue; }
    const kinds = new Set(state.map(x => K.electric_term_count(REPAIR, x.ports[a], x.ports[b])));
    if (kinds.size !== 1) throw Error('guard met a superposition of strict and quiet inputs');
    const strict = kinds.has(4);
    flags.push(strict ? 1 : 0);
    state = apply(state, a, b, pick);
    if (pick === changed && !strict && (here === a || here === b)) { const there = here === a ? b : a; walk.push([here, there]); here = there; }
  }
  distinct(state);
  return {state, flags, walk, final: here};
}
// Exact fractions from BigInt.
const gcd = (a, b) => { a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a; };
const frac = (p, q) => { if (p === 0n) return '0'; const g = gcd(p, q); p /= g; q /= g; return q === 1n ? p.toString() : p + '/' + q; };
const norm2 = state => state.reduce((s, t) => s + t.amp * t.amp, 0n);
// The reunion detector on (stock of u, reference). `route`: hops from the launch owner towards u (reader L).
function reunion(state, u, route = []) {
  const routeSeams = route.map(([p, q]) => seamOf(p, q)), v = varying(state, routeSeams), residual = new Map();
  for (const t of state) {
    if (t.ports[u] !== t.ref) continue;                      // the reference label is always one of the five codes
    let x = t;
    if (route.length) { x = clone(t); route.forEach(([p, q], k) => { x.flux[routeSeams[k]] += (p < q ? 1 : -1) * Q3[t.ports[u]]; }); }
    const k = keyWith(v, x, u, false);
    residual.set(k, (residual.get(k) || 0n) + t.amp);
  }
  let hit = 0n;
  for (const w of residual.values()) hit += w * w;
  return frac(hit, 5n * norm2(state));
}
function loadLaw(state, u) {
  const w = [0n, 0n, 0n];
  for (const t of state) w[LOAD[t.ports[u]]] += t.amp * t.amp;
  return w.map(v => frac(v, norm2(state)));
}
// C1: the stock of t goes to an ancilla and an independent stock takes its place.
const PLANTS = {
  'sharp code 1': [[1, '', 1n]], 'sharp code 2': [[2, '', 1n]], 'sharp code 3': [[3, '', 1n]], 'sharp code 4': [[4, '', 1n]], 'sharp code 5': [[5, '', 1n]],
  'equal superposition': CODES.map(c => [c, '', 1n]),
  'half of a fresh Choi pair': CODES.map(c => [c, 'Y' + c, 1n]),
  'half of a fresh weak determinant': [[4, 'Y5', 1n], [5, 'Y4', -1n]],
};
function plantedRelay(state, t, route) {
  const out = {};
  for (const [name, plant] of Object.entries(PLANTS)) {
    const work = [];
    for (const term of state) for (const [label, tag, amp] of plant) {
      const x = clone(term); x.extra = 'X' + term.ports[t] + tag; x.ports[t] = label; x.amp = term.amp * amp; work.push(x);
    }
    out[name] = [reunion(work, t), reunion(work, t, route)];
  }
  return out;
}
function fullSwap(state, s, route) {
  let work = state.map(clone);
  for (const [x, y] of route) work = apply(work, x, y, booked);
  const target = route[route.length - 1][1];
  const out = {target, M_target: reunion(work, target), L_target: reunion(work, target, route), M_home: reunion(work, s), load_law_target: loadLaw(work, target)};
  for (const [x, y] of route.slice().reverse()) work = apply(work, x, y, booked);
  out.M_home_after_inverse = reunion(work, s);
  return out;
}
// Code assignments of the other singles: five uniform, three from a fixed linear congruence.
const assignments = CODES.map(k => ['every other single at code ' + k, () => k]);
for (const salt of [21, 22, 23]) {
  let x = BigInt(SEED) * 1000n + BigInt(salt);
  const table = Array.from({length: N}, () => { x = (x * 6364136223846793005n + 1442695040888963407n) & ((1n << 64n) - 1n); return 1 + Number((x >> 33n) % 5n); });
  assignments.push(['seeded codes ' + salt, i => table[i]]);
}

// ---------------------------------------------------------------- the launches
const launches = [];
for (const delta of [-1, 1]) for (let s = 0; s < N; s++) {
  const prepared = HOME[s] + delta;
  if (prepared < 0 || prepared > 2) continue;
  const trialHome = HOME.slice(); trialHome[s] = prepared;
  const trial = sharpPass(trialHome);
  const path = [s], hops = [];
  for (let k = 0; k < schedule.length; k++) {
    const diff = [];
    for (let i = 0; i < N; i++) if (registered.history[k][i] !== trial.history[k][i]) diff.push(i);
    if (diff.length !== 1 || trial.history[k][diff[0]] - registered.history[k][diff[0]] !== delta) throw Error('the replicas do not differ at one owner by one load');
    if (diff[0] !== path[path.length - 1]) {
      const r = registered.receipts[k], q = trial.receipts[k];
      if (r.status + q.status !== 1) throw Error('a hop without exactly one strict replica');
      hops.push([path[path.length - 1], diff[0], q.rank, r.status === 1 ? 'registered' : 'launch']);
      path.push(diff[0]);
    }
  }
  const t = path[path.length - 1], route = path.slice(1).map((p, k) => [path[k], p]);
  const kind = HOME[s] === 0 ? 'V+' : HOME[s] === 2 ? 'D-' : delta === 1 ? 'D+' : 'V-';
  const taggedIsLaunch = kind === 'V+' || kind === 'D-';
  const taggedHome = taggedIsLaunch ? trialHome : HOME, taggedSharp = taggedIsLaunch ? trial : registered;
  if (taggedHome[s] !== 1) throw Error('no load-one stock at the launch owner in the tagged replica');
  const firstEnrolled = [0, 1, 2].find(k => enrolledAt(s, k, peer(s, k), backSlot(s, k)));
  const swapRoute = route.length ? route : firstEnrolled === undefined ? [] : [[s, peer(s, firstEnrolled)]];
  const perAssignment = [];
  let profile = null;
  for (const [, codeOf] of assignments) {
    const run = pass(taggedHome, s, codeOf, native);
    const sharpFlags = taggedSharp.receipts.map(r => r.status);
    if (run.flags.some((f, k) => f !== sharpFlags[k])) throw Error('state vector and sharp replay disagree on a guard flag');
    if (!profile) profile = Array.from({length: N}, (_, u) => reunion(run.state, u));
    const other = pass(taggedHome, s, codeOf, changed);
    perAssignment.push(JSON.stringify({
      terms: run.state.length, M_home: reunion(run.state, s), M_end: reunion(run.state, t), L_end: reunion(run.state, t, route),
      load_law_end: loadLaw(run.state, t), C1: plantedRelay(run.state, t, route), C2: swapRoute.length ? fullSwap(run.state, s, swapRoute) : null,
      C3: {final_holder: other.final, walk_hops: other.walk.length, M_home: reunion(other.state, s), M_final: reunion(other.state, other.final), L_final: reunion(other.state, other.final, other.walk)},
    }));
  }
  const closed = Array.from({length: N}, (_, u) => u === s ? '1' : taggedSharp.load[u] === 1 ? '1/25' : '0');
  launches.push({source: s, sign: delta, kind, tagged_replica: taggedIsLaunch ? 'launch' : 'registered', path, end_owner: t, hops,
    settled_load_at_end: [registered.load[t], trial.load[t]],
    assignments_agree: perAssignment.every(x => x === perAssignment[0]),
    M_profile_matches_closed_form_from_sharp_loads: profile.every((v, u) => v === closed[u]),
    C2_route: swapRoute, ...JSON.parse(perAssignment[0])});
}

const tally = (rows, key) => { const out = {}; for (const r of rows) { const k = String(key(r)); out[k] = (out[k] || 0) + 1; } return Object.fromEntries(Object.entries(out).sort()); };
const moved = launches.filter(x => x.end_owner !== x.source);        // the difference ends at another owner
const COLUMNS = ['source', 'sign', 'kind', 'tagged replica', 'path', 'end owner',
  'hops (from, to, dependency rank, replica with the strict write)', 'settled load at the end owner (registered, launch)',
  'M at the launch owner', 'M at the end owner', 'L at the end owner', 'load law at the end owner in the tagged replica',
  'C1 (the one value of all sixteen readings, or the table of the eight planted states)', 'C2 route',
  'C2 (target, M at target, L at target, M at the launch owner, load law at target, M at the launch owner after the inverse)',
  'C3 (final holder, walk hops, M at the launch owner, M at final holder, L at final holder)',
  'agreement over the code assignments of the other singles', 'terms of the state vector'];
const row = x => {
  const c1 = new Set(Object.values(x.C1).flat());
  return [x.source, x.sign, x.kind, x.tagged_replica, x.path, x.end_owner, x.hops, x.settled_load_at_end,
    x.M_home, x.M_end, x.L_end, x.load_law_end, c1.size === 1 ? [...c1][0] : x.C1, x.C2_route,
    x.C2 && [x.C2.target, x.C2.M_target, x.C2.L_target, x.C2.M_home, x.C2.load_law_target, x.C2.M_home_after_inverse],
    [x.C3.final_holder, x.C3.walk_hops, x.C3.M_home, x.C3.M_final, x.C3.L_final], x.assignments_agree, x.terms];
};
const result = {
  test: 'One body or a relay (row 02, Step 1), method B: Large Defect Collider replay and compiled kernel',
  release: RELEASE, seed: Number(SEED), level: LEVEL, owners: N,
  inputs_sha256: {kernel_lss_wasm: receipt.sha256, kernel_electric_pin: receipt.electric_pin, collider_modules: moduleDigests},
  reconstruction: {own_pass_field_mismatches_against_collider_settle: settleMismatch,
    services_strict_quiet_abstained: [1, 0, 3].map(k => registered.receipts.filter(r => r.status === k).length),
    home_loads_0_1_2: [0, 1, 2].map(v => HOME.filter(x => x === v).length), settled_loads_0_1_2: [0, 1, 2].map(v => registered.load.filter(x => x === v).length),
    enrolled_contacts: seams.length, launches: launches.length},
  summary: {launches: launches.length, difference_ends_at_another_owner: moved.length, difference_stays_at_the_launch_owner: launches.length - moved.length,
    code_assignments_of_the_other_singles: assignments.length,
    assignments_agree_on_every_launch: launches.every(x => x.assignments_agree),
    closed_form_matches_all_owner_profiles: launches.every(x => x.M_profile_matches_closed_form_from_sharp_loads),
    M_home_all_launches: tally(launches, x => x.M_home),
    M_end_where_the_difference_ends_at_another_owner: tally(moved, x => x.M_end),
    L_end_where_the_difference_ends_at_another_owner: tally(moved, x => x.L_end),
    largest_state_vector_terms: Math.max(...launches.map(x => x.terms)),
    C1_values: tally(launches.flatMap(x => Object.values(x.C1).flat()), v => v),
    C2: {with_route: launches.filter(x => x.C2).length, L_target: tally(launches.filter(x => x.C2), x => x.C2.L_target), M_target: tally(launches.filter(x => x.C2), x => x.C2.M_target),
      M_home: tally(launches.filter(x => x.C2), x => x.C2.M_home), M_home_after_inverse: tally(launches.filter(x => x.C2), x => x.C2.M_home_after_inverse)},
    C3: {left_home: launches.filter(x => x.C3.final_holder !== x.source).length, M_home: tally(launches, x => x.C3.M_home), M_final: tally(launches, x => x.C3.M_final), L_final: tally(launches, x => x.C3.L_final)}},
};
// Indented JSON with every flat array on one line and one line per launch.
const compact = x => JSON.stringify(x, null, 1).replace(/\[[^\[\]{}]*\]/g, m => '[' + m.slice(1, -1).replace(/\s*\n\s*/g, ' ').trim() + ']');
const rows = launches.map(x => '  ' + JSON.stringify(row(x))).join(',\n');
writeFileSync(join(HERE, 'reunion-collider.json'),
  compact({...result, launch_columns: COLUMNS, launches: '@launches@'}).replace('"@launches@"', () => '[\n' + rows + '\n ]') + '\n');
console.log(compact(result));
