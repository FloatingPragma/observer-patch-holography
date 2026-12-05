// The joint journal of the observers of complete Reciprocal Seam spheres, read with two estimators, with the
// Large Defect Collider only.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/horizon_area/collider_journals.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// 1. Registered seed, Levels 1 to 3: every observer's completed journal from the registered reader
//    (docs/LSS/causal-set.js, firstReceipts) on the registered preparation and settlement
//    (docs/LSS/native-preparation.js, native-settlement.js), and a decoder that rebuilds the home loads and
//    the enrolled gateways from the journals alone.
// 2. Ensemble, Levels 1 to 4: the same registered preparation and settlement on other seeds. Two readers of
//    the decoded journal fields (one home value per owner, one enrolled bit per native gateway):
//    (a) Shannon: the plug-in entropy of each field from its frequencies, with the first-order
//        (Miller-Madow) bias correction, summed; (b) count: log2 of the number of distinct values each field
//    shows, summed. Independence is checked on pairs of fields that touch.
// 3. Control: the offer probability per endpoint changed from 15/16 to 7/8 and to 15/32. The settlement with
//    supplied offers is a copy of the registered `settle`; it is checked byte for byte against it first.
// Writes collider-journals.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const RELEASE = '20261203-electric-seams-v1';
const LSS = join(COLLIDER, 'docs/LSS');
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const MODULES = ['native-preparation.js', 'native-settlement.js', 'causal-set.js', 'whole-sphere.js', 'sphere-frame.js'];
const moduleDigests = Object.fromEntries(MODULES.map(m => [m, sha(readFileSync(join(LSS, m)))]));
const load = m => import(pathToFileURL(join(LSS, m)).href);
const {enrolledSphere, homeLoad, offers, ballot, registeredSeeds} = await load('native-preparation.js');
const {nativeRegion, settle} = await load('native-settlement.js');
const {firstReceipts} = await load('causal-set.js');

const NONE = -1, log2 = Math.log2;
const P_STAR = 1.6309682414, QUARTER_BITS = P_STAR / 4 / Math.LN2;
const Hb = p => p <= 0 || p >= 1 ? 0 : -(p * log2(p) + (1 - p) * log2(1 - p));
const hL = log2(7) - 5 / 7 * log2(5), SUPPORT = log2(3) + 1.5;

// The enrolled gateways of a settled region, from the shared decision that both endpoints record.
function enrolledPeers(region, settled) {
  const n = region.owners, peers = new Int32Array(3 * n).fill(NONE);
  for (let i = 0; i < n; i++) for (let s = 0; s < 3; s++) if ((settled.words[3 * i + s] >> 4) !== 3) peers[3 * i + s] = region.peers[3 * i + s];
  return peers;
}
// Components of an enrolled wiring: label per owner and sizes.
function components(peers, n) {
  const label = new Int32Array(n).fill(NONE), sizes = [], queue = new Int32Array(n);
  for (let root = 0; root < n; root++) {
    if (label[root] !== NONE) continue;
    let head = 0, tail = 0; const id = sizes.length; label[root] = id; queue[tail++] = root;
    while (head < tail) { const a = queue[head++]; for (let s = 0; s < 3; s++) { const b = peers[3 * a + s]; if (b !== NONE && label[b] === NONE) { label[b] = id; queue[tail++] = b; } } }
    sizes.push(tail);
  }
  return {label, sizes};
}
const entropyOfCounts = (counts, total) => {
  let h = 0, k = 0;
  for (const c of counts) if (c > 0) { h -= c / total * log2(c / total); k++; }
  return {plug: h, mm: h + (k - 1) / (2 * total * Math.LN2), seen: k};
};

// ------------------------------------------------------------------------------------------------ 1
function registered() {
  const levels = [];
  for (const level of [1, 2, 3]) {
    const region = nativeRegion({level}), settled = settle(region), n = region.owners;
    const wiring = enrolledSphere({level}).wiring, peers = enrolledPeers(region, settled);
    let same = true; for (let k = 0; k < 3 * n; k++) if (peers[k] !== wiring.peers[k]) same = false;
    const {label, sizes} = components(peers, n);
    let gateways = 0; for (let k = 0; k < 3 * n; k++) if (peers[k] !== NONE) gateways++; gateways /= 2;
    const journals = []; let entries = 0, versions = 0;
    for (let a = 0; a < n; a++) {
      const {receipts, last, complete} = firstReceipts(wiring, a, n);
      if (!complete) throw Error('A journal of a complete sphere did not close.');
      journals.push(receipts.map(r => [r.offset, settled.home[r.offset], r.version, r.slot]));
      entries += receipts.length; versions += last + 1;
    }
    // Decoder: version 0 gives each home value, version 1 gives each enrolled gateway.
    const decodedLoad = new Int8Array(n).fill(-1), decodedPeers = new Int32Array(3 * n).fill(NONE);
    let disagreements = 0;
    journals.forEach((journal, a) => {
      for (const [origin, value, version, slot] of journal) {
        if (decodedLoad[origin] === -1) decodedLoad[origin] = value; else if (decodedLoad[origin] !== value) disagreements++;
        if (version === 1) decodedPeers[3 * a + slot] = origin;
      }
    });
    let loadsRecovered = 0, gatewaysRecovered = true;
    for (let i = 0; i < n; i++) if (decodedLoad[i] === settled.home[i]) loadsRecovered++;
    for (let k = 0; k < 3 * n; k++) if (decodedPeers[k] !== peers[k]) gatewaysRecovered = false;
    const hist = [0, 0, 0]; for (let i = 0; i < n; i++) hist[settled.home[i]]++;
    let offered = 0; for (let i = 0; i < n; i++) for (let s = 0; s < 3; s++) if (settled.offered[i] >> s & 1) offered++;
    levels.push({level, cells: n, observers_of_observer_0_component: sizes[label[0]],
      component_sizes: [...sizes].sort((a, b) => a - b), registered_wiring_equals_settlement_decisions: same,
      enrolled_gateways: gateways, native_gateways: 1.5 * n, home_load_histogram: hist, offers_made: offered,
      primary: {strict: settled.strict, quiet: settled.quiet, abstained: settled.abstained},
      journal: {origin_entries_all_observers: entries, versions_all_observers: versions},
      decoder: {home_loads_recovered: loadsRecovered, of: n, enrolled_gateways_recovered_exactly: gatewaysRecovered,
        value_disagreements_between_holders: disagreements}});
  }
  return levels;
}

// ------------------------------------------------------------------------------------------------ 2
// Seeds of the ensemble: a fixed stream of 64-bit words, one disjoint stream per level and arm.
const WORD = (1n << 64n) - 1n;
const mix = x => { x = (x ^ x >> 30n) * 0xbf58476d1ce4e5b9n & WORD; x = (x ^ x >> 27n) * 0x94d049bb133111ebn & WORD; return x ^ x >> 31n; };
const memberSeed = (k, stream = 0) => mix(0x5039n * 0x9e3779b97f4a7c15n + (BigInt(stream) << 40n) + BigInt(k) * 0xd1b54a32d192ed03n & WORD);

function ensembleRun(level, members, settleOne, stream = level) {
  const region = nativeRegion({level}), n = region.owners, native = [], edgeAt = new Int32Array(3 * n);
  for (let i = 0; i < n; i++) for (let s = 0; s < 3; s++) if (i < region.peers[3 * i + s]) { edgeAt[3 * i + s] = edgeAt[3 * region.peers[3 * i + s] + region.back[3 * i + s]] = native.length; native.push(3 * i + s); }
  const g = native.length, values = new Uint8Array(members * n), bits = new Uint8Array(members * g);
  const valueCount = new Int32Array(3 * n), bitCount = new Int32Array(g);
  for (let k = 0; k < members; k++) {
    const settled = settleOne(region, memberSeed(k, stream)), peers = enrolledPeers(region, settled);
    for (let i = 0; i < n; i++) { values[k * n + i] = settled.home[i]; valueCount[3 * i + settled.home[i]]++; }
    for (let e = 0; e < g; e++) if (peers[native[e]] !== NONE) { bits[k * g + e] = 1; bitCount[e]++; }
  }
  let loadPlug = 0, loadMM = 0, bitPlug = 0, bitMM = 0, count = 0;
  for (let i = 0; i < n; i++) { const h = entropyOfCounts([valueCount[3 * i], valueCount[3 * i + 1], valueCount[3 * i + 2]], members); loadPlug += h.plug; loadMM += h.mm; count += log2(h.seen); }
  for (let e = 0; e < g; e++) { const h = entropyOfCounts([bitCount[e], members - bitCount[e]], members); bitPlug += h.plug; bitMM += h.mm; count += log2(h.seen); }
  // Mutual information on pairs of fields that touch: value-value across a gateway, value-gateway, gateway-gateway at one owner.
  const mi = (a, ka, b, kb) => {
    const joint = new Int32Array(ka * kb), ma = new Int32Array(ka), mb = new Int32Array(kb);
    for (let k = 0; k < members; k++) { const x = a(k), y = b(k); joint[x * kb + y]++; ma[x]++; mb[y]++; }
    let v = 0; for (let x = 0; x < ka; x++) for (let y = 0; y < kb; y++) { const c = joint[x * kb + y]; if (c) v += c / members * log2(c * members / (ma[x] * mb[y])); }
    return v;
  };
  let vv = 0, vg = 0, gg = 0, pairs = 0;
  for (let e = 0; e < g && pairs < 600; e += Math.max(1, Math.floor(g / 600))) {
    const i = Math.floor(native[e] / 3), s = native[e] % 3, j = region.peers[3 * i + s], other = edgeAt[3 * i + (s + 1) % 3];
    vv += mi(k => values[k * n + i], 3, k => values[k * n + j], 3);
    vg += mi(k => values[k * n + i], 3, k => bits[k * g + e], 2);
    gg += mi(k => bits[k * g + e], 2, k => bits[k * g + other], 2); pairs++;
  }
  const bias = (ka, kb) => (ka - 1) * (kb - 1) / (2 * members * Math.LN2);
  return {level, cells: n, native_gateways: g, members,
    shannon_bits_per_cell: {plug_in: (loadPlug + bitPlug) / n, miller_madow: (loadMM + bitMM) / n, home_values: loadMM / n, enrolled_gateways: bitMM / n},
    count_bits_per_cell: count / n,
    independence_check: {pairs_of_each_kind: pairs, mean_mutual_information_bits: [vv / pairs, vg / pairs, gg / pairs],
      expected_from_finite_sample_alone: [bias(3, 3), bias(3, 2), bias(2, 2)], order: 'value-value, value-gateway, gateway-gateway'}};
}

// ------------------------------------------------------------------------------------------------ 3
// The registered offer word with a free rule. `rules.registered` must equal offers().
const streamWord = stream => mix(stream + 0xd1b54a32d192ed03n & WORD), offerStreams = [2n, 3n, 4n].map(streamWord);
function offersWith(seed, key, rule) {
  const owner = mix(BigInt(key) + 0x9e3779b97f4a7c15n & WORD); let mask = 0;
  for (let slot = 0; slot < 3; slot++) if (rule(mix(seed ^ owner ^ offerStreams[slot]))) mask |= 1 << slot;
  return mask;
}
const rules = {registered: w => (w & 15n) !== 0n,   // 15/16, the registered rule
  halved: w => (w & 31n) < 15n,                     // 15/32
  seven_eighths: w => (w & 7n) !== 0n};             // 7/8
const ruleProbability = {registered: '15/16', halved: '15/32', seven_eighths: '7/8'};
// The registered settlement with the offers supplied by a rule. Copied from native-settlement.js, `settle`.
function settleWith(region, seed, rule) {
  const {owners: n, keys, peers, back} = region;
  const home = new Uint8Array(n), load = new Uint8Array(n), offered = new Uint8Array(n);
  const words = new Uint8Array(3 * n).fill(255), ranks = new Uint16Array(3 * n).fill(65535), high = new Float64Array(n), low = new Uint16Array(n), last = new Uint16Array(n);
  for (let i = 0; i < n; i++) {
    const b = ballot(seed, keys[i]);
    high[i] = Number(b >> 11n); low[i] = Number(b & 2047n);
    home[i] = load[i] = homeLoad(seed, keys[i]); offered[i] = offersWith(seed, keys[i], rule);
  }
  const above = (a, b) => high[a] > high[b] || high[a] === high[b] && low[a] > low[b];
  const order = Uint32Array.from({length: n}, (_, i) => i).sort((a, b) => high[b] - high[a] || low[b] - low[a]);
  const count = {strict: 0, quiet: 0, abstained: 0}, slots = [0, 1, 2];
  for (const a of order) {
    slots.sort((i, j) => { const u = peers[3 * a + i], v = peers[3 * a + j]; return u === NONE ? v === NONE ? 0 : 1 : v === NONE || above(u, v) ? -1 : 1; });
    for (const s of slots) {
      const b = peers[3 * a + s];
      if (b === NONE || !above(a, b)) continue;
      const t = back[3 * a + s], before = load[a], other = load[b];
      let status = 0;
      if (!(offered[a] >> s & 1) || !(offered[b] >> t & 1)) { status = 3; count.abstained++; ranks[3 * a + s] = ranks[3 * b + t] = 0; }
      else {
        let depth = Math.max(last[a], last[b]);
        for (let k = 0; k < 3; k++) { const p = peers[3 * a + k], q = peers[3 * b + k]; if (p !== NONE && last[p] > depth) depth = last[p]; if (q !== NONE && last[q] > depth) depth = last[q]; }
        depth++; last[a] = last[b] = depth;
        for (let k = 0; k < 3; k++) { const p = peers[3 * a + k], q = peers[3 * b + k]; if (p !== NONE) last[p] = depth; if (q !== NONE) last[q] = depth; }
        ranks[3 * a + s] = ranks[3 * b + t] = depth;
        if (before === 2 && other === 0 || before === 0 && other === 2) { status = 1; count.strict++; load[a] = load[b] = 1; } else count.quiet++;
      }
      words[3 * a + s] = before | other << 2 | status << 4; words[3 * b + t] = other | before << 2 | status << 4;
    }
  }
  return {home, load, words, ranks, offered, ...count};
}
const same = (a, b) => a.length === b.length && a.every((x, i) => x === b[i]);

function controls() {
  const equality = [];
  for (const level of [1, 2, 3]) {
    const region = nativeRegion({level}); let all = true, checked = 0;
    for (const seed of [BigInt(registeredSeeds.sphere), ...Array.from({length: 12}, (_, k) => memberSeed(k, level))]) {
      const a = settle({...region, seed}), b = settleWith(region, seed, rules.registered);
      let offersEqual = true; for (let i = 0; i < region.owners; i++) if (offers(seed, region.keys[i]) !== b.offered[i]) offersEqual = false;
      if (!(offersEqual && same(a.home, b.home) && same(a.load, b.load) && same(a.words, b.words) && same(a.ranks, b.ranks)
        && same(a.offered, b.offered) && a.strict === b.strict && a.quiet === b.quiet && a.abstained === b.abstained)) all = false;
      checked++;
    }
    equality.push({level, seeds_checked: checked, every_record_byte_equal: all});
  }
  if (!equality.every(e => e.every_record_byte_equal)) throw Error('The copied settlement differs from the registered one.');
  const members = 2000, arms = [];
  for (const [name, p] of [['registered', 15 / 16], ['seven_eighths', 7 / 8], ['halved', 15 / 32]]) {
    const q = p * p, shannon = [], count = [];
    for (const level of [1, 2, 3]) {
      const row = ensembleRun(level, members, (region, seed) => settleWith(region, seed, rules[name]), level + 10 * (1 + Object.keys(rules).indexOf(name)));
      shannon.push(row.shannon_bits_per_cell.miller_madow); count.push(row.count_bits_per_cell);
    }
    arms.push({arm: name, offer_probability: ruleProbability[name], members_per_level: members, levels: [1, 2, 3],
      shannon_closed_form: hL + 1.5 * Hb(q), shannon_sampled: shannon, count_closed_form: SUPPORT, count_sampled: count});
  }
  const base = arms[0], change = arms.map(a => ({arm: a.arm,
    shannon_change_sampled: a.shannon_sampled.map((x, i) => x - base.shannon_sampled[i]),
    shannon_change_closed_form: a.shannon_closed_form - base.shannon_closed_form,
    count_change_sampled: a.count_sampled.map((x, i) => x - base.count_sampled[i])}));
  return {copied_settlement_equals_registered: equality, arms, change_from_registered_arm: change.slice(1)};
}

const result = {release: RELEASE, seed: registeredSeeds.sphere,
  ensemble_seeds: 'memberSeed(k, stream), k = 0 .. members - 1; stream = level for the ensemble, level + 10 (1 + arm index) for the control arms',
  inputs: {collider_modules_sha256: moduleDigests},
  quarter_area_bits_per_cell: QUARTER_BITS,
  closed_forms_bits_per_cell: {shannon_registered: hL + 1.5 * Hb(225 / 256), home_value: hL, enrolled_gateway: Hb(225 / 256), count: SUPPORT}};
result.registered_seed = registered();
result.ensemble = [1, 2, 3, 4].map(level => ensembleRun(level, level === 4 ? 2000 : 8000, (region, seed) => settle({...region, seed})));
result.control = controls();

// Indented JSON with every array of numbers on one line.
const compact = x => JSON.stringify(x, null, 1).replace(/\[[-\d.,e\s]+\]/g, m => m.replace(/\s+/g, '')) + '\n';
writeFileSync(join(HERE, 'collider-journals.json'), compact(result));
console.log(compact(result));
