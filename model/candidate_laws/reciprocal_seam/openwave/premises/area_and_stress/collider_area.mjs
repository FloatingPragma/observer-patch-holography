// Area test, method 1: the Large Defect Collider replay of the registered seed.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/area_and_stress/collider_area.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// For the complete Level 1 and Level 2 spheres of seed 2026120113:
// * settles the primary repair with docs/LSS/native-settlement.js and reads separations from
//   docs/LSS/consensus-sphere.js;
// * computes, for every enrolled seam, the exact probability that it hosts a strict birth under the ordinary
//   preparation (home loads independent with odds 1, 5, 1) with the Book of the seed held fixed;
// * builds two region families (observer balls and two-cell cuts) and, for each region, its volume (home records
//   inside), the registered coin count (strict births whose seam crosses the rim), its mean over the ordinary
//   preparation, and four boundary counts read without the coin count (carrier sides, enrolled rim seams, rim
//   matching, shell count);
// * compares readings and boundary counts at matched volume, with control (a) at equal boundary count and
//   control (b) with planted volume and area readings.
// Writes collider-area.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const LSS = join(COLLIDER, 'docs/LSS');
const RELEASE = '20261203-electric-seams-v1', SEED = 2026120113;
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const MODULES = ['native-settlement.js', 'native-preparation.js', 'consensus-sphere.js', 'whole-sphere.js',
  'sphere-frame.js', 'causal-set.js', 'sphere-geometry.js'];
const moduleDigests = Object.fromEntries(MODULES.map(m => [m, sha(readFileSync(join(LSS, m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(LSS, 'native-settlement.js')).href);
const {consensusSphere} = await import(pathToFileURL(join(LSS, 'consensus-sphere.js')).href);

// ---------- exact rationals on BigInt ----------
const gcd = (a, b) => {a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a;};
const Q = (n, d = 1n) => {if (d < 0n) {n = -n; d = -d;} const g = gcd(n, d) || 1n; return [n / g, d / g];};
const qadd = (x, y) => Q(x[0] * y[1] + y[0] * x[1], x[1] * y[1]);
const qstr = x => x[1] === 1n ? String(x[0]) : x[0] + '/' + x[1];
const qnum = x => Number(x[0]) / Number(x[1]);
const qcmp = (x, y) => {const l = x[0] * y[1], r = y[0] * x[1]; return l < r ? -1 : l > r ? 1 : 0;};

function analyse(level) {
  const region = nativeRegion({level}), s = settle(region), n = region.owners, {peers, back} = region;
  if (Number(region.seed) !== SEED) throw Error('the replay does not use the registered seed');
  const enrolled = (a, k) => !!((s.offered[a] >> k & 1) && (s.offered[peers[3 * a + k]] >> back[3 * a + k] & 1));
  // enrolled gateways, each once, with the rank that orders the services at an owner
  const seams = [], seamOf = new Map(), local = Array.from({length: n}, () => []);
  for (let a = 0; a < n; a++) for (let k = 0; k < 3; k++) {
    const b = peers[3 * a + k];
    if (a < b && enrolled(a, k)) {
      const rank = s.ranks[3 * a + k];
      if (rank === 0 || rank !== s.ranks[3 * b + back[3 * a + k]]) throw Error('rank mismatch');
      const g = {id: seams.length, a, b, rank, strict: (s.words[3 * a + k] >> 4) === 1};
      seams.push(g); seamOf.set(a + '_' + b, g); local[a].push(g); local[b].push(g);
    }
  }
  for (const row of local) {
    row.sort((x, y) => x.rank - y.rank);
    for (let i = 1; i < row.length; i++) if (row[i].rank === row[i - 1].rank) throw Error('tied ranks at an owner');
  }
  // replay of the primary repair for arbitrary home loads, in rank order (a linear extension of the service order)
  const byRank = [...seams].sort((x, y) => x.rank - y.rank);
  function settleLoads(home) {
    const load = Uint8Array.from(home), born = new Uint8Array(seams.length);
    for (const g of byRank) {const x = load[g.a], y = load[g.b]; if (x + y === 2 && x !== y) {load[g.a] = load[g.b] = 1; born[g.id] = 1;}}
    return {load, born};
  }
  {
    const r = settleLoads(s.home);
    for (let a = 0; a < n; a++) if (r.load[a] !== s.load[a]) throw Error('replay differs from settle at owner ' + a);
    for (const g of seams) if (!!r.born[g.id] !== g.strict) throw Error('replay differs from settle at a seam');
  }
  // Exact birth probability of a seam. The service at a seam depends only on the seams served earlier at its two
  // owners, recursively: a predecessor-closed set. Its seams are replayed in rank order over all home loads at
  // once. An owner's home load is drawn at its first seam of the set and summed out after its last one.
  const relMemo = new Map();
  const rel = g => {
    let set = relMemo.get(g.id); if (set) return set; set = new Set([g.id]);
    for (const x of [g.a, g.b]) for (const h of local[x]) {if (h.rank >= g.rank) break; for (const i of rel(h)) set.add(i);}
    relMemo.set(g.id, set); return set;
  };
  let ownersMax = 0;
  function birthProbability(g) {
    const list = [...rel(g)].map(i => seams[i]).sort((x, y) => x.rank - y.rank);
    if (list.at(-1) !== g) throw Error('the seam is not the last of its predecessor-closed set');
    const lastUse = new Map(); list.forEach((h, i) => {lastUse.set(h.a, i); lastUse.set(h.b, i);});
    const slot = new Map(), free = []; let slots = 0, drawn = 0;
    let states = new Map([[0, 1n]]), answer = 0n;           // key: base-3 digits of the live owners' loads
    const pow = k => 3 ** k;
    list.forEach((h, i) => {
      for (const x of [h.a, h.b]) if (!slot.has(x)) {
        const k = free.length ? free.pop() : slots++; slot.set(x, k); drawn++;
        const next = new Map();
        for (const [key, w] of states) for (const [v, odds] of [[0, 1n], [1, 5n], [2, 1n]]) {const nk = key + v * pow(k); next.set(nk, (next.get(nk) || 0n) + w * odds);}
        states = next;
      }
      const pa = pow(slot.get(h.a)), pb = pow(slot.get(h.b)), next = new Map();
      for (const [key, w] of states) {
        const x = Math.floor(key / pa) % 3, y = Math.floor(key / pb) % 3; let nk = key;
        if (x + y === 2 && x !== y) {nk = key + (1 - x) * pa + (1 - y) * pb; if (h === g) answer += w;}
        next.set(nk, (next.get(nk) || 0n) + w);
      }
      states = next;
      for (const x of [h.a, h.b]) if (lastUse.get(x) === i) {
        const k = slot.get(x), pk = pow(k), merged = new Map();
        for (const [key, w] of states) {const nk = key - (Math.floor(key / pk) % 3) * pk; merged.set(nk, (merged.get(nk) || 0n) + w);}
        states = merged; free.push(k); slot.set(x, -1);
      }
    });
    if (drawn > ownersMax) ownersMax = drawn;
    let total = 0n; for (const w of states.values()) total += w;
    if (total !== 7n ** BigInt(drawn)) throw Error('weights do not sum to one');
    return Q(answer, 7n ** BigInt(drawn));
  }
  for (const g of seams) g.pi = birthProbability(g);
  // brute-force check on every seam whose predecessor-closed set has at most 11 owners
  let bruteChecked = 0;
  for (const g of seams) {
    const list = [...rel(g)].map(i => seams[i]).sort((x, y) => x.rank - y.rank), owners = [...new Set(list.flatMap(h => [h.a, h.b]))];
    if (owners.length > 11) continue;
    const idx = new Map(owners.map((x, i) => [x, i])), load = new Uint8Array(owners.length); let num = 0n;
    for (let code = 0; code < 3 ** owners.length; code++) {
      let c = code, w = 1n; for (let i = 0; i < owners.length; i++) {load[i] = c % 3; c = Math.floor(c / 3); if (load[i] === 1) w *= 5n;}
      let born = false;
      for (const h of list) {const i = idx.get(h.a), j = idx.get(h.b); if (load[i] + load[j] === 2 && load[i] !== load[j]) {load[i] = load[j] = 1; if (h === g) born = true;}}
      if (born) num += w;
    }
    if (qcmp(Q(num, 7n ** BigInt(owners.length)), g.pi) !== 0) throw Error('brute force differs at seam ' + g.a + '-' + g.b);
    bruteChecked++;
  }
  let den = 1n; for (const g of seams) {const d = g.pi[1]; den = den * d / gcd(den, d);}
  for (const g of seams) g.num = g.pi[0] * (den / g.pi[1]);
  const piValues = new Map(); for (const g of seams) {const k = qstr(g.pi); piValues.set(k, (piValues.get(k) || 0) + 1);}
  const sumPi = seams.reduce((t, g) => qadd(t, g.pi), [0n, 1n]);
  const sorted = [...seams].sort((x, y) => qcmp(x.pi, y.pi));

  // ---------- observers and their separations ----------
  const model = consensusSphere({level}), m = model.observers, keys = model.keys, sep = model.separation, last = model.last;

  // ---------- region counts ----------
  function measures(members) {
    const inside = new Uint8Array(n); for (const a of members) inside[a] = 1;
    let side = 0, enr = 0, real = 0, mean = 0n; const rim = [];
    for (const a of members) for (let k = 0; k < 3; k++) {
      const b = peers[3 * a + k]; if (inside[b]) continue;
      side++;
      if (enrolled(a, k)) {enr++; const g = seamOf.get(Math.min(a, b) + '_' + Math.max(a, b)); rim.push([a, b]); mean += g.num; if (g.strict) real++;}
    }
    // rim matching: a maximum matching of the enrolled rim seams (inside owner to outside owner)
    const adj = new Map(); for (const [a, b] of rim) {if (!adj.has(a)) adj.set(a, []); adj.get(a).push(b);}
    const match = new Map();
    const aug = (a, seen) => {for (const b of adj.get(a)) {if (seen.has(b)) continue; seen.add(b); if (!match.has(b) || aug(match.get(b), seen)) {match.set(b, a); return true;}} return false;};
    let cap = 0; for (const a of adj.keys()) if (aug(a, new Set())) cap++;
    return {V: members.length, side, enr, cap, real, mean};
  }
  // observer balls: the origins observer i holds at journal version r, equal sets once
  const balls = [], seen = new Set();
  for (let i = 0; i < m; i++) for (let r = 0; r < last[i]; r++) {
    const members = []; let shell = 0;
    for (let j = 0; j < m; j++) {const d = sep[i * m + j]; if (d <= r) members.push(keys[j]); else if (d === r + 1) shell++;}
    const key = members.join(',');
    if (seen.has(key)) continue; seen.add(key);
    balls.push({...measures(members), shell});
  }
  // two-cell cuts: every pair of owners that share a carrier gateway
  const cuts = [];
  for (let a = 0; a < n; a++) for (let k = 0; k < 3; k++) {const b = peers[3 * a + k]; if (a < b) cuts.push({...measures([a, b]), shell: null});}

  // ---------- matched comparisons ----------
  const readings = {coin_count: r => [BigInt(r.real), 1n], mean_coin_count: r => [r.mean, den]};
  function compare(regions, S, A, matchKey) {
    // Pairs of regions with equal matchKey and different A; the coefficient of a pair is dS/dA. Extremes are
    // located in double precision and evaluated exactly; the pooled value sum(dS dA)/sum(dA^2) is exact.
    const groups = new Map();
    for (const r of regions) {const k = matchKey(r); if (k == null) continue; if (!groups.has(k)) groups.set(k, []); groups.get(k).push(r);}
    let common = 1n; const cache = new Map();
    for (const r of regions) {const v = S(r); cache.set(r, v); common = common * v[1] / gcd(common, v[1]);}
    const num = r => {const v = cache.get(r); return v[0] * (common / v[1]);};
    let pairs = 0, lo = Infinity, hi = -Infinity, loPair = null, hiPair = null, sxy = 0n, sxx = 0n;
    for (const list of groups.values()) {
      const N = list.length, Sn = list.map(num), Sf = Sn.map(Number), Af = list.map(A), cf = Number(common);
      let sS = 0n, sA = 0n, sSA = 0n, sAA = 0n;
      for (let i = 0; i < N; i++) {const a = BigInt(Af[i]); sS += Sn[i]; sA += a; sSA += Sn[i] * a; sAA += a * a;}
      sxy += BigInt(N) * sSA - sS * sA; sxx += BigInt(N) * sAA - sA * sA;
      for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) {
        const dA = Af[j] - Af[i];
        if (dA === 0) continue;
        pairs++;
        const c = (Sf[j] - Sf[i]) / cf / dA;
        if (c < lo) {lo = c; loPair = [i, j, list];}
        if (c > hi) {hi = c; hiPair = [i, j, list];}
      }
    }
    if (!pairs) return {pairs: 0};
    const exact = ([i, j, list]) => Q(num(list[j]) - num(list[i]), common * BigInt(A(list[j]) - A(list[i])));
    const least = exact(loPair), greatest = exact(hiPair), pooled = Q(sxy, common * sxx);
    return {pairs, least: qstr(least), greatest: qstr(greatest), least_decimal: +qnum(least).toFixed(6),
      greatest_decimal: +qnum(greatest).toFixed(6), pooled: qstr(pooled), pooled_decimal: +qnum(pooled).toFixed(6),
      one_coefficient: qcmp(least, greatest) === 0};
  }
  const counts = {own_boundary_words: r => r.real, carrier_sides: r => r.side, enrolled_rim_seams: r => r.enr,
    rim_matching: r => r.cap, shell_count: r => r.shell};
  const out = {level, owners: n, main_component: m, greatest_separation: model.antipodal,
    settlement: {strict: s.strict, quiet: s.quiet, abstained: s.abstained, enrolled_seams: seams.length,
      births: seams.filter(g => g.strict).map(g => [g.a, g.b])},
    birth_probability_per_enrolled_seam: {
      least: qstr(sorted[0].pi), least_decimal: +qnum(sorted[0].pi).toFixed(6), least_seam: [sorted[0].a, sorted[0].b],
      greatest: qstr(sorted.at(-1).pi), greatest_decimal: +qnum(sorted.at(-1).pi).toFixed(6),
      mean_decimal: +(qnum(sumPi) / seams.length).toFixed(6), expected_births: qstr(sumPi),
      distinct_values: piValues.size, owners_in_a_predecessor_closed_set_max: ownersMax,
      seams_checked_by_brute_force: bruteChecked},
    seams_a_b_rank_strict_probability: seams.map(g => [g.a, g.b, g.rank, g.strict ? 1 : 0, qstr(g.pi)]),
    families: {}};
  for (const [name, regions] of [['observer_balls', balls], ['two_cell_cuts', cuts]]) {
    const fam = {regions: regions.length, volumes: new Set(regions.map(r => r.V)).size, matched_volume: {},
      control_a_equal_count: {}, control_b_planted: {}};
    if (name === 'two_cell_cuts') {
      const census = {}; for (const r of regions) {const k = 'words ' + 2 ** r.real; census[k] = (census[k] || 0) + 1;}
      fam.cuts_by_boundary_words = census;
    }
    for (const [an, A] of Object.entries(counts)) {
      if (an === 'shell_count' && name !== 'observer_balls') continue;
      for (const [sn, S] of Object.entries(readings)) {
        fam.matched_volume[sn + ' against ' + an] = compare(regions, S, A, r => r.V);
        fam.control_a_equal_count[sn + ' at equal ' + an] = compare(regions, S, r => r.V, A);
      }
      const planted = {volume: r => [BigInt(r.V), 1n], area: r => [BigInt(A(r)), 1n], area_plus_volume: r => [BigInt(A(r) + r.V), 1n]};
      for (const [pn, P] of Object.entries(planted)) {
        const matched = compare(regions, P, A, r => r.V), equal = compare(regions, P, r => r.V, A);
        fam.control_b_planted[pn + ' with ' + an] = {
          matched_volume_pairs: matched.pairs, matched_volume_coefficient: matched.pairs ? [matched.least, matched.greatest] : null,
          equal_count_pairs: equal.pairs, volume_coefficient: equal.pairs ? [equal.least, equal.greatest] : null};
      }
    }
    out.families[name] = fam;
  }
  return out;
}

const compact = text => text.replace(/\[\s+([^[\]{}]*?)\s+\]/g, (_, inner) => '[' + inner.split(/,\s+/).join(', ') + ']');
const result = {release: RELEASE, seed: SEED, generated_by: 'collider_area.mjs',
  unit: 'bits (one two-ended coin = ln 2 nats)', preparation: 'home loads independent with odds 1, 5, 1; Book of the seed held fixed',
  inputs: {collider_modules_sha256: moduleDigests}, levels: [1, 2].map(analyse)};
writeFileSync(join(HERE, 'collider-area.json'), compact(JSON.stringify(result, null, 1)) + '\n');
for (const L of result.levels) {
  const b = L.birth_probability_per_enrolled_seam;
  console.log(`Level ${L.level}: ${L.owners} owners, ${L.settlement.enrolled_seams} enrolled seams, ${L.settlement.births.length} births;` +
    ` birth probability per seam ${b.least} to ${b.greatest}, ${b.distinct_values} distinct values`);
  for (const [name, fam] of Object.entries(L.families)) {
    console.log(`  ${name}: ${fam.regions} regions, ${fam.volumes} volumes`);
    for (const [k, v] of Object.entries(fam.matched_volume)) if (v.pairs)
      console.log(`    ${k}: ${v.pairs} pairs, ${v.least} to ${v.greatest}, pooled ${v.pooled_decimal}, one coefficient ${v.one_coefficient}`);
  }
}
