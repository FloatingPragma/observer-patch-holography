// Method A of the free-body census, with the Large Defect Collider only.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/free_body/collider_census.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// * Settles the complete Level 1 and Level 2 spheres of the registered seed with the collider replay
//   (docs/LSS/native-settlement.js), as tools/settle.mjs does.
// * Evaluates every completed sharp material operation with the collider's compiled kernel
//   (docs/LSS/engine/lss.wasm, src/electric.rs: Repair, Exchange, Withhold) after checking the module
//   digest against its receipt.
// * For every settled single (settled load one) and every enrolled or abstained gateway, records whether
//   the operation (a) moves the single to another owner, (b) changes its constituent counts, (c) changes
//   the label or seam flux read by the peer.
// * Controls: changed law A (every quiet service becomes a full exchange), changed law B (the unguarded
//   joined-seam write, written here from the joined-seam README without the RER code), and two planted
//   constituent-changing terms.
// * Complete alphabet: every kernel term on all 49 ordered label pairs.
// Writes collider-settlement.json (per-owner settled records) and collider-census.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const RELEASE = '20261203-electric-seams-v1', SEED = '2026120113';

const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const ENGINE = join(COLLIDER, 'docs/LSS/engine');
const wasm = readFileSync(join(ENGINE, 'lss.wasm'));
const receipt = JSON.parse(readFileSync(join(ENGINE, 'module.json'), 'utf8'));
const digest = sha(wasm);
if (digest !== receipt.sha256) throw Error('Kernel digest differs from its receipt');
const modules = ['native-settlement.js', 'native-preparation.js', 'whole-sphere.js', 'sphere-frame.js', 'causal-set.js'];
const moduleDigests = Object.fromEntries(modules.map(m => [m, sha(readFileSync(join(COLLIDER, 'docs/LSS', m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(COLLIDER, 'docs/LSS/native-settlement.js')).href);
const K = (await WebAssembly.instantiate(wasm)).instance.exports;
if (K.electric_abi_version() !== 1) throw Error('ABI');
const REPAIR = 0, EXCHANGE = 1, WITHHOLD = 2;

// Labels: 0 vacancy, 1-3 colours, 4 weak upper, 5 weak lower, 6 double (SPEC.md).
const LOAD = [0, 1, 1, 1, 1, 1, 2];
const NC = [0, 1, 1, 1, 0, 0, 0];
const NW = [0, 0, 0, 0, 1, 1, 2];
const Q3 = [0, 1, 1, 1, 0, -3, -3];
for (let s = 0; s < 7; s++) if (K.electric_charge_thirds(s) !== Q3[s]) throw Error('charge table');

// Kernel terms; probability = (amplitude in halves)^2 / 4, kept as integer quarters.
function terms(op, l, r) {
  const n = K.electric_term_count(op, l, r), out = [];
  for (let b = 0; b < n; b++) {
    const f = i => K.electric_term_value(op, l, r, b, i);
    out.push({left: f(0), right: f(1), quarters: f(2) ** 2, coin: f(3), collar: f(4), dflux: f(5)});
  }
  if (out.reduce((s, t) => s + t.quarters, 0) !== 4) throw Error('kernel probabilities do not sum to one');
  return out;
}
// Changed law B: the unguarded write of the joined-seam README. Equal loads keep their stocks; for unequal
// loads with one code stock the stock goes to the slot that the balanced loads s//2 + c p, s//2 + (1 - c) p
// give load one; a double and a vacancy write the weak determinant. Coin amplitude 1/sqrt 2.
function fairWrite(l, r) {
  const a = LOAD[l], b = LOAD[r], out = [];
  for (const c of [0, 1]) {
    const s = a + b, p = s % 2, y = [Math.floor(s / 2) + c * p, Math.floor(s / 2) + (1 - c) * p];
    if (a === b) out.push({left: l, right: r, quarters: 2, dflux: 0});
    else if ((l === 0 && r === 6) || (l === 6 && r === 0)) {
      out.push({left: 4, right: 5, quarters: 1, dflux: Q3[4] - Q3[l]});
      out.push({left: 5, right: 4, quarters: 1, dflux: Q3[5] - Q3[l]});
    } else {
      const slot = {[a]: l, [b]: r};
      const nl = slot[y[0]], nr = slot[y[1]];
      out.push({left: nl, right: nr, quarters: 2, dflux: Q3[nl] - Q3[l]});
    }
  }
  return out;
}
const OPS = {
  ordinary_contact: (l, r) => terms(REPAIR, l, r),
  abstention: (l, r) => terms(WITHHOLD, l, r),
  booked_exchange: (l, r) => terms(EXCHANGE, l, r),
  booked_exchange_then_inverse: (l, r) => terms(EXCHANGE, l, r).flatMap(t =>
    terms(EXCHANGE, t.left, t.right).map(u => ({left: u.left, right: u.right, quarters: t.quarters * u.quarters / 4, dflux: t.dflux + u.dflux}))),
  changed_quiet_to_exchange: (l, r) => K.electric_term_count(REPAIR, l, r) === 4 ? terms(REPAIR, l, r) : terms(EXCHANGE, l, r),
  changed_unguarded_write: fairWrite,
  planted_colour_to_weak: (l, r) => [{left: (l >= 1 && l <= 3) ? 4 : l, right: r, quarters: 4, dflux: 0}],
  planted_weak_from_vacancy: (l, r) => [{left: l, right: r === 0 ? 4 : r, quarters: 4, dflux: 0}],
};
const KIND = {ordinary_contact: 'native', abstention: 'native', booked_exchange: 'booked',
  booked_exchange_then_inverse: 'booked', changed_quiet_to_exchange: 'changed law (control)',
  changed_unguarded_write: 'changed law (control)', planted_colour_to_weak: 'planted (control)',
  planted_weak_from_vacancy: 'planted (control)'};

// One operation on one basis input: the single's label x at the left end, the peer's label y at the right.
function classify(op, x, y) {
  let moved = 0, constituent = 0, totalConstituent = 0, peerChanged = 0;
  const ambiguous = x === y;
  for (const t of op(x, y)) {
    const p = t.quarters;
    const moves = !ambiguous && t.right === x && t.left === y;
    if (moves) moved += p;
    const mine = moves ? t.right : t.left;
    if (NC[mine] !== NC[x] || NW[mine] !== NW[x]) constituent += p;
    if (NC[t.left] + NC[t.right] !== NC[x] + NC[y] || NW[t.left] + NW[t.right] !== NW[x] + NW[y]) totalConstituent += p;
    if (t.right !== y || t.dflux !== 0) peerChanged += p;
  }
  return {moved, constituent, totalConstituent, peerChanged, ambiguous};
}

function settleSphere(level) {
  const region = nativeRegion({level});
  const rows = settle(region);
  const n = region.owners;
  const owner = [];
  for (let i = 0; i < n; i++) owner.push({
    home: rows.home[i], load: rows.load[i], formed: rows.formed[i], partner: rows.partner[i], offered: rows.offered[i],
    peers: [0, 1, 2].map(s => region.peers[3 * i + s]), back: [0, 1, 2].map(s => region.back[3 * i + s]),
    words: [0, 1, 2].map(s => rows.words[3 * i + s]), ranks: [0, 1, 2].map(s => rows.ranks[3 * i + s])});
  if (region.seed.toString() !== SEED) throw Error('seed');
  return {level, owners: n, strict: rows.strict, quiet: rows.quiet, abstained: rows.abstained, maxDepth: rows.maxDepth, owner};
}

const codes = o => o.load === 0 ? [0] : o.load === 2 ? [6] : (o.formed === 2 ? [4, 5] : [1, 2, 3, 4, 5]);
const enrolledAt = (S, o, s) => Boolean((o.offered >> s & 1) && (S.owner[o.peers[s]].offered >> o.back[s] & 1));

const census = {release: RELEASE, seed: SEED,
  inputs: {kernel_lss_wasm_sha256: digest, kernel_electric_pin: receipt.electric_pin, replay_module_sha256: moduleDigests},
  spheres: {}, alphabet: {}};
const settlement = {release: RELEASE, seed: SEED, inputs: census.inputs, spheres: {}};
for (const level of [1, 2]) {
  const S = settleSphere(level);
  const field = k => S.owner.map(o => o[k]);
  settlement.spheres['L' + level] = {owners: S.owners, strict: S.strict, quiet: S.quiet, abstained: S.abstained, highest_rank: S.maxDepth,
    home: field('home'), load: field('load'), formed: field('formed'), partner: field('partner'), offered: field('offered'),
    peers: field('peers').flat(), back: field('back').flat(), words: field('words').flat(), ranks: field('ranks').flat()};
  const singles = S.owner.map((o, i) => [o, i]).filter(([o]) => o.load === 1);
  let enrolledContacts = 0, strictReady = 0, strictReadyAbstained = 0;
  for (let i = 0; i < S.owners; i++) for (let s = 0; s < 3; s++) {
    const j = S.owner[i].peers[s];
    if (j < 0 || j < i) continue;
    const ready = Math.abs(S.owner[i].load - S.owner[j].load) === 2;
    if (enrolledAt(S, S.owner[i], s)) { enrolledContacts++; if (ready) strictReady++; } else if (ready) strictReadyAbstained++;
  }
  const per = {};
  for (const name of Object.keys(OPS)) per[name] = {kind: KIND[name], instances: 0, basis_inputs: 0, equal_label_inputs: 0,
    instances_moving: 0, instances_changing_own_constituents: 0, instances_changing_total_constituents: 0,
    instances_changing_peer_record: 0, moved_probability_sum: 0, singles_moved: 0};
  for (const [o] of singles) {
    const movedHere = {};
    for (let s = 0; s < 3; s++) {
      const j = o.peers[s], enrolled = enrolledAt(S, o, s);
      for (const [name, op] of Object.entries(OPS)) {
        if ((name === 'abstention') === enrolled) continue; // abstention only on gateways not offered by both ends
        const rec = per[name];
        rec.instances++;
        let mv = false, cc = false, tc = false, pc = false, probSum = 0, n = 0;
        for (const x of codes(o)) for (const y of codes(S.owner[j])) {
          const c = classify(op, x, y);
          rec.basis_inputs++;
          if (c.ambiguous) rec.equal_label_inputs++;
          const norm = name === 'booked_exchange_then_inverse' ? 16 : 4;
          if (c.moved) mv = true;
          if (!c.ambiguous) { probSum += c.moved / norm; n++; }
          if (c.constituent) cc = true;
          if (c.totalConstituent) tc = true;
          if (c.peerChanged) pc = true;
        }
        if (mv) { rec.instances_moving++; movedHere[name] = true; }
        if (cc) rec.instances_changing_own_constituents++;
        if (tc) rec.instances_changing_total_constituents++;
        if (pc) rec.instances_changing_peer_record++;
        if (n) rec.moved_probability_sum += probSum / n;
      }
    }
    for (const name of Object.keys(movedHere)) per[name].singles_moved++;
  }
  census.spheres['L' + level] = {
    owners: S.owners, primary: {strict: S.strict, quiet: S.quiet, abstained: S.abstained, highest_rank: S.maxDepth},
    settled_loads_0_1_2: [0, 1, 2].map(v => S.owner.filter(o => o.load === v).length),
    settled_singles: singles.length,
    prepared_code_singles: singles.filter(([o]) => o.formed === 1).length,
    formed_weak_halves: singles.filter(([o]) => o.formed === 2).length,
    single_gateways_enrolled: singles.reduce((n, [o]) => n + [0, 1, 2].filter(s => enrolledAt(S, o, s)).length, 0),
    single_gateways_abstained: singles.reduce((n, [o]) => n + [0, 1, 2].filter(s => !enrolledAt(S, o, s)).length, 0),
    enrolled_contacts: enrolledContacts, strict_ready_enrolled_contacts_after_settlement: strictReady,
    strict_ready_unenrolled_contacts_after_settlement: strictReadyAbstained,
    operations: per,
  };
}

// Complete alphabet of the compiled kernel.
for (const [name, op] of [['repair', REPAIR], ['exchange', EXCHANGE], ['withhold', WITHHOLD]]) {
  const r = {columns: 0, terms: 0, colour_total_changed: 0, weak_total_changed: 0, charge_total_changed: 0, load_total_changed: 0,
    load_one_label_leaves_its_end: 0, columns_with_a_load_one_label: 0, strict_columns: 0};
  for (let l = 0; l < 7; l++) for (let m = 0; m < 7; m++) {
    r.columns++;
    const n = K.electric_term_count(op, l, m);
    if (n === 4) r.strict_columns++;
    if (LOAD[l] === 1 || LOAD[m] === 1) r.columns_with_a_load_one_label++;
    for (let b = 0; b < n; b++) {
      const a = K.electric_term_value(op, l, m, b, 0), c = K.electric_term_value(op, l, m, b, 1);
      r.terms++;
      if (NC[a] + NC[c] !== NC[l] + NC[m]) r.colour_total_changed++;
      if (NW[a] + NW[c] !== NW[l] + NW[m]) r.weak_total_changed++;
      if (Q3[a] + Q3[c] !== Q3[l] + Q3[m]) r.charge_total_changed++;
      if (LOAD[a] + LOAD[c] !== LOAD[l] + LOAD[m]) r.load_total_changed++;
      if ((LOAD[l] === 1 && a !== l) || (LOAD[m] === 1 && c !== m)) r.load_one_label_leaves_its_end++;
    }
  }
  census.alphabet[name] = r;
}

// Indented JSON with every array of numbers on one line.
const compact = x => JSON.stringify(x, null, 1).replace(/\[[-\d.,\s]+\]/g, m => m.replace(/\s+/g, '')) + '\n';
writeFileSync(join(HERE, 'collider-settlement.json'), compact(settlement));
writeFileSync(join(HERE, 'collider-census.json'), compact(census));
console.log(compact(census));
