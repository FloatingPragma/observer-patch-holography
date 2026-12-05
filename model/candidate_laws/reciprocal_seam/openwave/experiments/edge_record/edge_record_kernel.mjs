// The complete two-ended record of the rim of one region, method 2: the Collider replay of the seed and its
// compiled kernel.
//
// From the RER root, after edge_record.py:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/edge_record/edge_record_kernel.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// Offers, ballots, service ranks and home loads come from the Collider replay of the registered seed
// (docs/LSS/native-settlement.js); no archive is read. Every comparison term comes from the compiled kernel
// docs/LSS/engine/lss.wasm (operation `repair`, through docs/LSS/electric-field.js). The law of the rim records is
// taken by brute force over every home-load word of the predecessor-closed set of the four rim seams of the cut
// {1, 25} (3^14 words, weight 5 per single), in whole numbers below 2^53 and BigInt fractions.
// The counting rules of the two-ended record and the label alphabets of the exposed stocks are those of method 1
// (edge_record.py), written again here. The agreement of the two methods therefore checks the source of the Book and
// the source of the terms, and not those rules.
// Stops if a value differs from edge-record.json. Writes edge-record-kernel.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const LSS = join(COLLIDER, 'docs/LSS');
const RELEASE = '20261203-electric-seams-v1', SEED = 2026120113, INSIDE = [1, 25];
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const MODULES = ['native-settlement.js', 'native-preparation.js', 'electric-field.js', 'whole-sphere.js', 'sphere-frame.js', 'causal-set.js'];
const moduleDigests = Object.fromEntries(MODULES.map(m => [m, sha(readFileSync(join(LSS, m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(LSS, 'native-settlement.js')).href);
const {materialTerms} = await import(pathToFileURL(join(LSS, 'electric-field.js')).href);
const wasm = readFileSync(join(LSS, 'engine/lss.wasm')), receipt = JSON.parse(readFileSync(join(LSS, 'engine/module.json')));
if (sha(wasm) !== receipt.sha256) throw Error('kernel differs from its receipt');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const theirsPath = join(HERE, 'edge-record.json'), theirs = JSON.parse(readFileSync(theirsPath));
if (theirs.release !== RELEASE || theirs.seed !== SEED) throw Error('edge-record.json is for another run');
const fail = why => {throw Error('DIFFERS FROM METHOD 1: ' + why);};
const same = (a, b, why) => {if (JSON.stringify(a) !== JSON.stringify(b)) fail(why + ': ' + JSON.stringify(a) + ' against ' + JSON.stringify(b));};

// ---------- exact fractions ----------
const gcd = (a, b) => {a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a;};
const show = (n, d) => {n = BigInt(n); d = BigInt(d); const g = gcd(n, d) || 1n; n /= g; d /= g; return d === 1n ? String(n) : n + '/' + d;};

// ---------- the Book of the seed ----------
const region = nativeRegion({level: 1}), s = settle(region), n = region.owners, {peers, back} = region;
if (Number(region.seed) !== SEED) throw Error('the replay does not use the registered seed');
const enrolled = (a, k) => !!((s.offered[a] >> k & 1) && (s.offered[peers[3 * a + k]] >> back[3 * a + k] & 1));
const seams = [], local = Array.from({length: n}, () => []);
for (let a = 0; a < n; a++) for (let k = 0; k < 3; k++) {
  const b = peers[3 * a + k];
  if (a < b && enrolled(a, k)) {
    const g = {a, b, rank: s.ranks[3 * a + k], strict: (s.words[3 * a + k] >> 4) === 1};
    if (!g.rank || g.rank !== s.ranks[3 * b + back[3 * a + k]]) throw Error('rank mismatch');
    seams.push(g); local[a].push(g); local[b].push(g);
  }
}
for (const row of local) row.sort((x, y) => x.rank - y.rank);
// the guard of this script, applied in rank order to the whole sphere, equals the Collider settlement of the seed
{
  const load = Uint8Array.from(s.home);
  for (const g of [...seams].sort((x, y) => x.rank - y.rank)) {
    const x = load[g.a], y = load[g.b], strict = x + y === 2 && x !== y;
    if (strict !== g.strict) throw Error('the replay differs from the Collider settlement at seam ' + g.a + '-' + g.b);
    if (strict) load[g.a] = load[g.b] = 1;
  }
  for (let a = 0; a < n; a++) if (load[a] !== s.load[a]) throw Error('the replay differs from the Collider settlement at owner ' + a);
}
const inside = new Set(INSIDE);
let sides = 0; const rim = [];
for (const a of INSIDE) for (let k = 0; k < 3; k++) {
  const b = peers[3 * a + k]; if (inside.has(b)) continue;
  sides++;
  if (enrolled(a, k)) rim.push({g: seams.find(g => g.a === Math.min(a, b) && g.b === Math.max(a, b)), inn: a, out: b});
}
// predecessor-closed set of the rim: every seam served earlier at an owner of a member, recursively
const closed = new Set();
const grow = g => {if (closed.has(g)) return; closed.add(g); for (const x of [g.a, g.b]) for (const h of local[x]) if (h.rank < g.rank) grow(h);};
for (const r of rim) grow(r.g);
const order = [...closed].sort((x, y) => x.rank - y.rank || x.a - y.a), owners = [...new Set(order.flatMap(g => [g.a, g.b]))].sort((x, y) => x - y);
same(owners, theirs.cut.predecessor_closed_set.owners, 'owners of the predecessor-closed set');
same(order.map(g => [g.a, g.b, g.rank]), theirs.cut.predecessor_closed_set.seams_a_b_rank, 'seams of the predecessor-closed set');
same(rim.map(r => [r.inn, r.out, r.g.rank, r.g.strict ? 1 : 0]), theirs.cut.rim_seams_inside_outside_rank_registered_strict, 'rim seams');
same([sides, rim.length], [theirs.cut.four_wiring_counts.carrier_sides, theirs.cut.four_wiring_counts.enrolled_rim_seams], 'carrier sides and enrolled rim seams');
const idx = new Map(owners.map((x, i) => [x, i])), m = owners.length;
const plan = order.map(g => {const j = rim.findIndex(r => r.g === g); return {i: idx.get(g.a), j: idx.get(g.b), rim: j, innIsA: j >= 0 && rim[j].inn === g.a, inner: inside.has(g.a) && inside.has(g.b)};});

// one home-load word of the predecessor-closed set, replayed in rank order: mark 0 quiet, else the inside signed collar
function skeleton(load) {
  const mark = new Array(rim.length).fill(0);
  mark.inner = 0;                                   // 1 when the two inside owners form with each other
  for (const p of plan) {
    const x = load[p.i], y = load[p.j];
    if (x + y === 2 && x !== y) {
      if (p.rim >= 0) mark[p.rim] = p.innIsA ? x - y : y - x;
      if (p.inner) mark.inner = 1;
      load[p.i] = load[p.j] = 1;
    }
  }
  return mark;
}

// ---------- the kernel's terms, as the two ends hold them ----------
const STOCK = [0, null, 6];
function strictRecords(loadIn) {
  const left = STOCK[loadIn], right = STOCK[2 - loadIn], mine = materialTerms(kernel, 'repair', left, right), other = materialTerms(kernel, 'repair', right, left);
  if (mine.length !== 4 || other.length !== 4) throw Error('a strict write has four terms');
  return mine.map(t => {
    const u = other.filter(o => o.coin === t.coin && o.left === t.right && o.right === t.left);
    if (u.length !== 1 || u[0].collar !== -t.collar || u[0].changeThirds !== -t.changeThirds || u[0].amplitudeHalves ** 2 !== t.amplitudeHalves ** 2 || t.amplitudeHalves ** 2 !== 1)
      throw Error('the two ends disagree on a term');
    return {inner: ['strict', t.collar, t.coin, t.changeThirds, t.left], outer: ['strict', -t.collar, t.coin, -t.changeThirds, t.right]};
  });
}
let quietPairs = 0;
for (let l = 0; l < 7; l++) for (let r = 0; r < 7; r++) {
  const terms = materialTerms(kernel, 'repair', l, r);
  if ((l === 0 && r === 6) || (l === 6 && r === 0)) {if (terms.length !== 4) throw Error('strict pair'); continue;}
  const [t] = terms;
  if (terms.length !== 1 || t.left !== l || t.right !== r || t.amplitudeHalves !== 2 || t.coin !== null || t.collar !== null || t.changeThirds !== 0) throw Error('a quiet comparison leaves a record');
  quietPairs++;
}
same(quietPairs, theirs.registered_write.quiet_ordered_stock_pairs_with_one_term_no_collar_flux_unchanged, 'quiet census');
// the kernel's amplitude is the same for both coin labels on every other reading of the pair
let coinFactor = true;
for (const [l, r] of [[6, 0], [0, 6]]) {
  const terms = materialTerms(kernel, 'repair', l, r);
  for (const t of terms) if (terms.find(u => u.coin !== t.coin && u.left === t.left && u.right === t.right && u.changeThirds === t.changeThirds && u.collar === t.collar)?.amplitudeHalves !== t.amplitudeHalves) coinFactor = false;
}
same(coinFactor, theirs.registered_write.amplitude_equal_for_both_coin_labels_on_every_other_reading, 'coin amplitudes');
for (const [name, loadIn] of [['inside_double_outside_vacancy', 2], ['inside_vacancy_outside_double', 0]])
  same(strictRecords(loadIn).map(r => ['1/4', r.inner, r.outer]).sort(), [...theirs.registered_write[name]].sort(), 'the four strict terms, ' + name);

const COMPLETE = 'complete (signed collar, coin, flux, own stock)', COIN = 'coin (the registered coin reader)';
const PROJECT = {
  [COMPLETE]: r => r,
  'signed collar, coin and flux': r => r.slice(0, 4),
  'coin and flux': r => r.length === 1 ? r : [r[0], r[2], r[3]],
  [COIN]: r => r.length === 1 ? r : [r[0], r[2]],
  'flux': r => r.length === 1 ? r : [r[0], r[3]],
  'signed collar': r => r.length === 1 ? r : [r[0], r[1]],
  'guard receipt': r => r.slice(0, 1),
};
// every two-ended rim record of one skeleton; each has weight 4^-(crossing births)
function completions(mark) {
  let list = [{inner: [], outer: []}];
  for (const v of mark) {
    const options = v === 0 ? [{inner: ['quiet'], outer: ['quiet']}] : strictRecords(v > 0 ? 2 : 0);
    list = list.flatMap(c => options.map(o => ({inner: [...c.inner, o.inner], outer: [...c.outer, o.outer]})));
  }
  return list;
}
const countWords = (records, f) => new Set(records.map(c => JSON.stringify([c.inner.map(f), c.outer.map(f)]))).size;

// ---------- brute force over every home-load word of the predecessor-closed set ----------
const total = 7 ** m, law = new Map(), lawInner = new Map(), load = new Uint8Array(m), posIn = INSIDE.map(x => idx.get(x));
for (let code = 0; code < 3 ** m; code++) {
  let c = code, w = 1;
  for (let i = 0; i < m; i++) {load[i] = c % 3; c = (c - load[i]) / 3; if (load[i] === 1) w *= 5;}
  const homes = posIn.map(i => load[i]), mark = skeleton(load), key = homes.join(',') + '|' + mark.join(',');
  law.set(key, (law.get(key) || 0) + w);
  lawInner.set(key + '|' + mark.inner, (lawInner.get(key + '|' + mark.inner) || 0) + w);
}
let sum = 0; for (const w of law.values()) sum += w;
if (sum !== total || !Number.isSafeInteger(total)) throw Error('weights do not sum to 7^' + m);

// counts at a fixed home-load word depend on the skeleton only
const byCounts = new Map(), byK = [0, 0, 0];
for (const [key, w] of law) {
  const mark = key.split('|')[1].split(',').map(Number), k = mark.filter(v => v).length, recs = completions(mark);
  const full = countWords(recs, PROJECT[COMPLETE]), coin = countWords(recs, PROJECT[COIN]);
  if (full !== 4 ** k || coin !== 2 ** k || countWords(recs, PROJECT.flux) !== 2 ** k || countWords(recs, PROJECT['signed collar']) !== 1 || recs.length !== 4 ** k)
    throw Error('a count is not a power of the number of crossing births');
  byK[k] += w; byCounts.set(coin + ',' + full, (byCounts.get(coin + ',' + full) || 0) + w);
}
const coinLaw = byK.map(w => show(w, total));
same(coinLaw, theirs.control_1_coin_law.probability_of_1_2_4_coin_words, 'the coin law');
const dec = (num, den) => +(Number(num) / Number(den)).toFixed(6);
const countLaw = [...byCounts].map(([k, w]) => [...k.split(',').map(Number), show(w, total), dec(w, total)]).sort((x, y) => x[0] - y[0]);
same(countLaw, theirs.every_home_load_word.coin_words_and_complete_two_ended_words_with_probability, 'the law of the counts');
const mean = (f) => {let t = 0n; byK.forEach((w, k) => {t += BigInt(w) * BigInt(f(k));}); return [t, show(t, total)];};
const identity = theirs.every_home_load_word.finite_identity_with_the_home_word_as_interior_outcome;
same(mean(k => k)[1], theirs.every_home_load_word.mean_crossing_births, 'mean crossing births');
same(mean(k => 2 * k)[1], theirs.every_home_load_word.mean_log2_complete_count_bits[0], 'mean log2 of the complete count');
same(mean(k => 4 ** k)[1], identity.E_complete_count, 'E of the complete count');
same(mean(k => 2 ** k)[1], identity.E_coin_count, 'E of the coin count');
same(String(mean(k => 4 ** k)[0]), String(identity.joint_words_N_with_the_complete_record), 'the number of joint words');

// ---------- named words ----------
const home = owners.map(x => s.home[x]);
const WORDS = [['w_A', home], ['w_B', owners.map(() => 1)], ['w_C', owners.map((x, i) => x === 66 ? 1 : home[i])]];
const BOOK = {'home loads only': () => [], "home loads and the inside owners' own stocks": inner => inner.map(r => r.length === 1 ? null : r[4]),
  "home loads, own stocks and the inside ends' readings of collar, coin and flux": inner => inner};
const named = {};
for (const [name, word] of WORDS) {
  const mark = skeleton(Uint8Array.from(word)), recs = completions(mark), ref = theirs.home_load_words[name];
  named[name] = {home_loads_in_the_order_of_the_owners_of_the_set: word, rim_skeleton_quiet_0_or_inside_signed_collar: [...mark],
    crossing_births: mark.filter(v => v).length, two_ended_words: Object.fromEntries(Object.entries(PROJECT).map(([p, f]) => [p, countWords(recs, f)])),
    bookings_interior_words_and_exterior_completions_of_each: {}};
  // three bookings of the shared facts: what the interior outcome holds of the inside ends
  for (const [label, g] of Object.entries(BOOK)) {
    const groups = new Map();
    for (const c of recs) {const k = JSON.stringify(g(c.inner)); if (!groups.has(k)) groups.set(k, new Set()); groups.get(k).add(JSON.stringify(c.outer));}
    const sizes = new Set([...groups.values()].map(v => v.size));
    if (sizes.size !== 1) throw Error('the interior words of one booking differ in completions');
    named[name].bookings_interior_words_and_exterior_completions_of_each[label] = [groups.size, [...sizes][0]];
  }
  for (const key of Object.keys(named[name])) same(named[name][key], ref[key], name + ': ' + key);
}

// ---------- the label words of the exposed stocks under the two declared alphabets ----------
// Labels of an inside stock: vacancy 1, double 1, a formed stock 2 (the kernel's two weak labels), a single that
// never formed 5 or 1. Counted from the alphabet. The order against the complete record is taken over two words
// drawn independently from the ordinary preparation.
const formedLabels = new Set(materialTerms(kernel, 'repair', 6, 0).map(t => t.left)).size;
const ALPHABETS = {'five labels per single that never formed': 5, 'one label per single that never formed': 1};
function exposed(homes, mark, inner, single) {
  if (inner) return formedLabels;
  let count = 1;
  INSIDE.forEach((x, i) => {
    if (rim.some((r, j) => r.inn === x && mark[j])) count *= formedLabels; else if (homes[i] === 1) count *= single;
  });
  return count;
}
const lawList = map => [...map].sort((x, y) => x[0] - y[0]).map(([c, w]) => [c, show(w, total), dec(w, total)]);
const exposedStocks = {};
for (const [label, single] of Object.entries(ALPHABETS)) {
  const byExposed = new Map(), joint = new Map();
  for (const [key, w] of lawInner) {
    const [h, mk, inner] = key.split('|'), mark = mk.split(',').map(Number), count = exposed(h.split(',').map(Number), mark, inner === '1', single);
    const pair = 4 ** mark.filter(v => v).length + ',' + count;
    byExposed.set(count, (byExposed.get(count) || 0) + w); joint.set(pair, (joint.get(pair) || 0) + w);
  }
  const classes = [...joint].map(([k, w]) => [...k.split(',').map(Number), BigInt(w)]);
  let opposite = 0n, sameWay = 0n;
  for (const [a1, b1, w1] of classes) for (const [a2, b2, w2] of classes) {
    if (a1 === a2 || b1 === b2) continue;
    if ((a1 < a2) === (b1 < b2)) sameWay += w1 * w2; else opposite += w1 * w2;
  }
  const square = BigInt(total) * BigInt(total);
  const at = WORDS.map(([, word]) => {const mark = skeleton(Uint8Array.from(word)); return exposed(posIn.map(i => word[i]), mark, mark.inner === 1, single);});
  exposedStocks[label] = {label_words_at_w_A_w_B_w_C: at, law_of_the_label_words: lawList(byExposed),
    two_words_drawn_independently_from_the_ordinary_preparation: {opposite: [show(opposite, square), dec(opposite, square)], same: [show(sameWay, square), dec(sameWay, square)]}};
  const ref = theirs.exposed_stocks_counted_from_a_declared_label_alphabet[label];
  same(at, ref.label_words_at_w_A_w_B_w_C, label + ': label words at the named words');
  same(exposedStocks[label].law_of_the_label_words, ref.law_of_the_label_words, label + ': law of the label words');
  same(exposedStocks[label].two_words_drawn_independently_from_the_ordinary_preparation, ref.order_against_the_complete_record.two_words_drawn_independently_from_the_ordinary_preparation, label + ': order against the complete record');
}

// for the ruler test: agreement of the two inside signed collars given two crossing births
let twoBirths = 0n, agreeing = 0n;
for (const [key, w] of law) {
  const marks = key.split('|')[1].split(',').map(Number).filter(v => v);
  if (marks.length === 2) {twoBirths += BigInt(w); if (marks[0] === marks[1]) agreeing += BigInt(w);}
}
const agreement = [show(agreeing, twoBirths), dec(agreeing, twoBirths)];
same(agreement, theirs.ruler_test_on_this_cut.probability_that_the_two_inside_signed_collars_agree_given_two_crossing_births, 'sign agreement given two crossing births');

// ---------- the interior word names the two inside home loads alone ----------
const regionTable = {};
for (let h1 = 0; h1 < 3; h1++) for (let h2 = 0; h2 < 3; h2++) {
  const prefix = h1 + ',' + h2 + '|'; let mass = 0; const cond = {[COMPLETE]: new Map(), [COIN]: new Map()};
  for (const [key, w] of law) if (key.startsWith(prefix)) {
    mass += w;
    const mark = key.split('|')[1].split(',').map(Number), recs = completions(mark);   // each record has weight w / recs.length
    for (const name of [COMPLETE, COIN]) for (const c of recs) {
      const word = JSON.stringify(c.outer.map(PROJECT[name])), old = cond[name].get(word) || [0n, 1n];
      const num = old[0] * BigInt(recs.length) + BigInt(w) * old[1], den = old[1] * BigInt(recs.length), g = gcd(num, den);
      cond[name].set(word, [num / g, den / g]);
    }
  }
  const row = [show(mass, total)], ref = theirs.interior_word_is_the_two_inside_home_loads.inside_home_loads_of_owners_1_and_25['[' + h1 + ', ' + h2 + ']'];
  for (const name of [COMPLETE, COIN]) {
    const weights = [...cond[name].values()].map(([a, b]) => [a, b * BigInt(mass)]), cmp = (x, y) => (x[0] * y[1] < y[0] * x[1] ? -1 : x[0] * y[1] > y[0] * x[1] ? 1 : 0);
    const sorted = [...weights].sort(cmp), entropy = -weights.map(([a, b]) => Number(a) / Number(b)).reduce((t, p) => t + p * Math.log2(p), 0);
    if (Math.abs(entropy - ref[row.length + 4]) > 1e-6) fail('entropy at inside loads ' + h1 + ',' + h2);
    row.push(weights.length, cmp(sorted[0], sorted.at(-1)) === 0, show(...sorted[0]), show(...sorted.at(-1)), Math.abs(+entropy.toFixed(6)));
  }
  const exact = list => list.filter((_, i) => i !== 5 && i !== 10);       // the two entropies are compared above, to 1e-6
  same(exact(row), exact(ref), 'the row of inside loads ' + h1 + ',' + h2);
  regionTable['[' + h1 + ', ' + h2 + ']'] = row;
}

// ---------- control 2, the planted law: a collar at every enrolled comparison ----------
// Transcription of native_event of the contrast-memory law: output loads for coin c are (s/2 + c p, s/2 + (1 - c) p)
// with s = a + b and p = s mod 2. Compared below with method 1, which takes the registered charged_write.
// Like the tally of method 1 it does not pass through `completions` and `countWords`.
function plantedCoinWords(word) {
  let states = new Map([[word.join(',') + '|', 1]]);            // loads | coin word of the rim seams served; weights in units of 2^-(seams served)
  for (const p of plan) {
    const next = new Map();
    for (const [key, w] of states) {
      const [l, coins] = key.split('|'), d = l.split(',').map(Number), a = d[p.i], b = d[p.j], t = a + b, par = t % 2, half = (t - par) / 2;
      for (const c of [0, 1]) {
        const e = [...d]; e[p.i] = half + c * par; e[p.j] = half + (1 - c) * par;
        const k = e.join(',') + '|' + (p.rim >= 0 ? coins + p.rim + ':' + c + ';' : coins);
        next.set(k, (next.get(k) || 0) + w);
      }
    }
    states = next;
  }
  const words = new Map();
  for (const [key, w] of states) {const c = key.split('|')[1]; words.set(c, (words.get(c) || 0) + w);}
  return {coin_words: words.size, equally_weighted: new Set(words.values()).size === 1};
}
const planted = {};
for (const [name, word] of [['registered', home], ['every owner single', owners.map(() => 1)]]) {
  planted['cut [1, 25], word ' + name] = {enrolled_rim_seams: rim.length, ...plantedCoinWords(word)};
  const ref = theirs.control_2_planted_law_collar_at_every_enrolled_comparison['cut [1, 25], word ' + name];
  same(planted['cut [1, 25], word ' + name], {enrolled_rim_seams: ref.enrolled_rim_seams, coin_words: ref.coin_words, equally_weighted: ref.equally_weighted}, 'planted law, word ' + name);
}

const result = {release: RELEASE, seed: SEED, generated_by: 'edge_record_kernel.mjs', level: 1, owners: n,
  preparation: 'home loads independent with odds 1, 5, 1; Book of the seed held fixed',
  inputs: {collider_modules_sha256: moduleDigests, kernel_lss_wasm_sha256: sha(wasm), kernel_electric_pin: receipt.electric_pin,
    edge_record_json_sha256: sha(readFileSync(theirsPath))},
  method: 'brute force over ' + 3 ** m + ' home-load words of ' + m + ' owners; Book from the seed replay; terms from the kernel',
  cut: {owners_inside: INSIDE, carrier_sides: sides, enrolled_rim_seams: rim.length,
    rim_seams_inside_outside_rank_registered_strict: rim.map(r => [r.inn, r.out, r.g.rank, r.g.strict ? 1 : 0])},
  control_1_coin_law: {probability_of_1_2_4_coin_words: coinLaw, decimal: byK.map(w => dec(w, total))},
  every_home_load_word: {coin_words_and_complete_two_ended_words_with_probability: countLaw, mean_crossing_births: mean(k => k)[1],
    mean_log2_complete_count_bits: mean(k => 2 * k)[1], E_coin_count: mean(k => 2 ** k)[1], E_complete_count: mean(k => 4 ** k)[1],
    joint_words_N_with_the_complete_record: Number(mean(k => 4 ** k)[0])},
  home_load_words: named,
  interior_word_is_the_two_inside_home_loads: {columns: theirs.interior_word_is_the_two_inside_home_loads.columns, inside_home_loads_of_owners_1_and_25: regionTable},
  control_2_planted_law_collar_at_every_enrolled_comparison: planted,
  kernel_amplitude_equal_for_both_coin_labels_on_every_other_reading: coinFactor,
  exposed_stocks_counted_from_a_declared_label_alphabet: exposedStocks,
  probability_that_the_two_inside_signed_collars_agree_given_two_crossing_births: agreement,
  agreement_with_method_1: 'every value above equals edge-record.json'};
const compact = text => text.replace(/\[\s+([^[\]{}]*?)\s+\]/g, (_, inner) => '[' + inner.split(/,\s+/).join(', ') + ']');
writeFileSync(join(HERE, 'edge-record-kernel.json'), compact(JSON.stringify(result, null, 1)) + '\n');
console.log('cut', INSIDE, 'carrier sides', sides, 'enrolled rim seams', rim.length, '; predecessor-closed set:', m, 'owners,', order.length, 'seams;', 3 ** m, 'home-load words');
console.log('coin law:', JSON.stringify(coinLaw), JSON.stringify(result.control_1_coin_law.decimal));
console.log('law of (coin words, complete words):', JSON.stringify(countLaw));
for (const [name, r] of Object.entries(named)) console.log(name, 'crossing births', r.crossing_births, 'complete', r.two_ended_words[COMPLETE], 'coin', r.two_ended_words[COIN], 'flux', r.two_ended_words.flux, 'signed collar', r.two_ended_words['signed collar'],
  'bookings (interior words, completions of each)', JSON.stringify(Object.values(r.bookings_interior_words_and_exterior_completions_of_each)));
for (const [k, r] of Object.entries(regionTable)) console.log('inside home loads', k, JSON.stringify(r));
for (const [label, r] of Object.entries(exposedStocks)) console.log('exposed stocks,', label, JSON.stringify(r.label_words_at_w_A_w_B_w_C), JSON.stringify(r.two_words_drawn_independently_from_the_ordinary_preparation));
console.log('planted law:', JSON.stringify(planted));
console.log('every value equals method 1 (edge-record.json)');
