// Sign test, method 2: the Large Defect Collider replay of the seed and its compiled kernel.
//
// From the RER root, after pair_seam.py:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/area_and_stress/pair_seam_kernel.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// The settled records come from the Collider replay of the seed (docs/LSS/native-settlement.js), the strict write
// and the full exchange from the compiled kernel (docs/LSS/engine/lss.wasm, operations `repair` and `exchange`,
// through docs/LSS/electric-field.js), after its digest is checked against the kernel receipt. The kernel is
// compiled from the registered electric law; this method shares no source text with pair_seam.py. Amplitudes are
// integers in halves, weights BigInt. For every strict birth of Levels 1 and 2, either member and arms D and F,
// it reads the squared load contrast and the odd-exchange probability of every enrolled bond that touches the
// pair, the declared bond generator summed over those bonds and over the whole sphere in arm I, and stops if any
// value differs from pair-seam.json. Writes pair-seam-kernel.json beside this file.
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
const MODULES = ['native-settlement.js', 'native-preparation.js', 'electric-field.js', 'whole-sphere.js',
  'sphere-frame.js', 'causal-set.js'];
const moduleDigests = Object.fromEntries(MODULES.map(m => [m, sha(readFileSync(join(LSS, m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(LSS, 'native-settlement.js')).href);
const {materialTerms} = await import(pathToFileURL(join(LSS, 'electric-field.js')).href);
const bytes = readFileSync(join(LSS, 'engine/lss.wasm')), receipt = JSON.parse(readFileSync(join(LSS, 'engine/module.json')));
const digest = sha(bytes);
if (digest !== receipt.sha256) throw Error('kernel differs from its receipt');
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const KAPPA = 8n, LOAD = [0, 1, 1, 1, 1, 1, 2], FINE = [[0], [1, 2, 3, 4, 5], [6]], DOWN = 5;
const gcd = (a, b) => {a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a;};
const show = (n, d) => {if (d < 0n) {n = -n; d = -d;} const g = gcd(n, d) || 1n; n /= g; d /= g; return d === 1n ? String(n) : n + '/' + d;};

// One formed pair: terms {a, b, flux (outward at the lower address, thirds), mark, amplitude in halves}.
function pairTerms(homeA, homeB) {
  const terms = materialTerms(kernel, 'repair', FINE[homeA][0], FINE[homeB][0]);
  if (terms.length !== 4) throw Error('not a strict write');
  return terms.map(t => ({a: t.left, b: t.right, flux: t.changeThirds, mark: t.coin + ':' + t.collar, amp: t.amplitudeHalves}));
}
// Odd-exchange probability of the full exchange on the bond (x, y) and its squared load contrast.
function reading(x, y, S, arm) {
  const {load, partner, home} = S, cluster = [...new Set([x, y, partner.get(x), partner.get(y)].filter(o => o !== undefined))];
  const pairs = []; for (const o of cluster) {const p = partner.get(o); if (p !== undefined && o < p) pairs.push([o, p]);}
  const free = cluster.filter(o => !partner.has(o));
  let fines = [[]]; for (const o of free) fines = fines.flatMap(f => FINE[load[o]].map(v => [...f, v]));
  const hit = arm && pairs.some(p => p[0] === arm.pair[0] && p[1] === arm.pair[1]);
  const branches = hit ? (arm.mode === 'D' ? [[1n, 2n, false], [1n, 2n, true]] : [[1n, 1n, true]]) : [[1n, 1n, false]];
  const lo = Math.min(x, y), hi = Math.max(x, y), own = pairs.findIndex(p => p[0] === lo && p[1] === hi);
  let oddN = 0n, oddD = 1n, conN = 0n, conD = 1n;
  const add = (n, d, N, D) => [N * d + n * D, D * d];
  for (const fine of fines) for (const [bn, bd, flip] of branches) {
    let configs = [{stock: new Map(free.map((o, i) => [o, fine[i]])), flux: [], marks: [], amp: 1}];
    pairs.forEach(p => {
      const terms = pairTerms(home[p[0]], home[p[1]]);
      configs = configs.flatMap(c => terms.map(t => {
        let amp = c.amp * t.amp;
        if (flip && p[0] === arm.pair[0] && p[1] === arm.pair[1] && (arm.member === p[0] ? t.a : t.b) === DOWN) amp = -amp;
        const stock = new Map(c.stock); stock.set(p[0], t.a); stock.set(p[1], t.b);
        return {stock, flux: [...c.flux, t.flux], marks: [...c.marks, t.mark], amp};
      }));
    });
    const label = (stock, flux, marks) => cluster.map(o => stock.get(o)).join(',') + '|' + flux.join(',') + '|' + marks.join(',');
    const wave = new Map(configs.map(c => [label(c.stock, c.flux, c.marks), c.amp]));
    const scale = 4n ** BigInt(pairs.length);
    let overlap = 0n, norm = 0n, contrast = 0n;
    for (const c of configs) {
      norm += BigInt(c.amp * c.amp);
      const d = LOAD[c.stock.get(x)] - LOAD[c.stock.get(y)]; contrast += BigInt(c.amp * c.amp * d * d);
      const [t] = materialTerms(kernel, 'exchange', c.stock.get(lo), c.stock.get(hi));
      const stock = new Map(c.stock); stock.set(lo, t.left); stock.set(hi, t.right);
      let flux = c.flux;
      if (own >= 0) {flux = [...c.flux]; flux[own] += t.changeThirds;}
      else if (t.changeThirds !== 0) continue;             // the bond's own flux leaves its reference: orthogonal
      const other = wave.get(label(stock, flux, c.marks));
      if (other !== undefined) overlap += BigInt(c.amp * other);
    }
    if (norm !== scale) throw Error('unnormalised wave');
    const w = BigInt(fines.length);
    [oddN, oddD] = add(bn * (norm - overlap), bd * 2n * scale * w, oddN, oddD);
    [conN, conD] = add(bn * contrast, bd * scale * w, conN, conD);
  }
  return {odd: [oddN, oddD], contrast: [conN, conD]};
}
function analyse(level) {
  const region = nativeRegion({level}), s = settle(region), n = region.owners, {peers, back} = region;
  if (Number(region.seed) !== SEED) throw Error('the replay does not use the registered seed');
  const bonds = [], partner = new Map(), births = [];
  for (let a = 0; a < n; a++) for (let k = 0; k < 3; k++) {
    const b = peers[3 * a + k];
    if (a < b && (s.offered[a] >> k & 1) && (s.offered[b] >> back[3 * a + k] & 1)) {
      bonds.push([a, b]);
      if ((s.words[3 * a + k] >> 4) === 1) {births.push([a, b]); partner.set(a, b); partner.set(b, a);}
    }
  }
  const S = {load: s.load, home: s.home, partner};
  const generator = (arm, only) => {
    let N = 0n, D = 1n; const detail = new Map();
    for (const [x, y] of bonds) {
      if (only && !only.has(x + '-' + y)) continue;
      const r = reading(x, y, S, arm); detail.set(x + '-' + y, r);
      N = N * r.contrast[1] * r.odd[1] + (KAPPA * r.contrast[0] * r.odd[1] + r.odd[0] * r.contrast[1]) * D;
      D = D * r.contrast[1] * r.odd[1]; const g = gcd(N, D) || 1n; N /= g; D /= g;
    }
    return {N, D, detail};
  };
  const base = generator(null, null);
  const out = {level, owners: n, enrolled_bonds: bonds.length, births, declared_generator_whole_sphere_arm_I: show(base.N, base.D), pairs: []};
  for (const pair of births) {
    const near = new Set(bonds.filter(([x, y]) => pair.includes(x) || pair.includes(y)).map(([x, y]) => x + '-' + y));
    const ref = generator(null, near), own = ref.detail.get(pair.join('-'));
    const row = {pair, arm_I_pair_seam_contrast_and_odd: [show(...own.contrast), show(...own.odd)], arms: {}};
    for (const member of pair) for (const mode of ['D', 'F']) {
      const got = generator({pair, member, mode}, near), changed = {};
      for (const [k, r] of got.detail) {
        const q = ref.detail.get(k);
        if (show(...r.odd) !== show(...q.odd) || show(...r.contrast) !== show(...q.contrast))
          changed[k] = [show(r.odd[0] * q.odd[1] - q.odd[0] * r.odd[1], r.odd[1] * q.odd[1]),
            show(r.contrast[0] * q.contrast[1] - q.contrast[0] * r.contrast[1], r.contrast[1] * q.contrast[1])];
      }
      row.arms[mode + ', Z on owner ' + member] = {generator_minus_arm_I: show(got.N * ref.D - ref.N * got.D, got.D * ref.D),
        bonds_that_changed_odd_and_contrast: changed};
    }
    out.pairs.push(row);
  }
  return out;
}

const firstPath = join(HERE, 'pair-seam.json');
const firstBytes = readFileSync(firstPath), first = JSON.parse(firstBytes);
if (first.release !== RELEASE || first.seed !== SEED) throw Error('pair-seam.json is for another run');
const result = {release: RELEASE, seed: SEED, generated_by: 'pair_seam_kernel.mjs',
  inputs: {kernel_lss_wasm_sha256: digest, kernel_electric_pin: receipt.electric_pin, collider_modules_sha256: moduleDigests,
    pair_seam_json_sha256: sha(firstBytes)},
  levels: [1, 2].map(analyse)};
// compare with method 1
result.levels.forEach((L, i) => {
  const P = first.levels[i];
  const same = (x, y) => JSON.stringify(x) === JSON.stringify(y);
  if (L.declared_generator_whole_sphere_arm_I !== P.declared_generator_whole_sphere_arm_I || !same(L.births, P.births))
    throw Error('method 2 differs from method 1 at level ' + L.level);
  L.pairs.forEach((row, j) => {
    const q = P.pairs[j];
    if (!same(row.arm_I_pair_seam_contrast_and_odd, q.arm_I_pair_seam_contrast_and_odd)) throw Error('arm I differs at ' + row.pair);
    for (const [k, v] of Object.entries(row.arms)) {
      const w = q.arms[k];
      if (!w || w.generator_minus_arm_I !== v.generator_minus_arm_I ||
          !same(w.bonds_that_changed_odd_and_contrast, v.bonds_that_changed_odd_and_contrast)) throw Error('arm ' + k + ' differs at ' + row.pair);
    }
  });
  const d = new Set(L.pairs.flatMap(r => Object.entries(r.arms).filter(([k]) => k.startsWith('D')).map(([, v]) => v.generator_minus_arm_I)));
  const f = new Set(L.pairs.flatMap(r => Object.entries(r.arms).filter(([k]) => k.startsWith('F')).map(([, v]) => v.generator_minus_arm_I)));
  console.log(`level ${L.level}: ${L.births.length} births; declared generator over the sphere, arm I: ${L.declared_generator_whole_sphere_arm_I};` +
    ` arm D minus arm I: ${[...d].join(' ')}; arm F minus arm I: ${[...f].join(' ')}`);
});
console.log('method 2 (compiled kernel) equals method 1 (registered Python) on every pair, member, arm and bond');
const compact = text => text.replace(/\[\s+([^[\]{}]*?)\s+\]/g, (_, inner) => '[' + inner.split(/,\s+/).join(', ') + ']');
writeFileSync(join(HERE, 'pair-seam-kernel.json'), compact(JSON.stringify(result, null, 1)) + '\n');
