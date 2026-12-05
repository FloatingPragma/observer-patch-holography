// Row 19, experiment E, method 2: the census of pay_census.py recomputed with the Large Defect Collider.
//
// From the RER root, after pay_census.py:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/joint_record_payment/pay_census_kernel.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// The settled Level 1 and Level 2 spheres come from the replay of the seed (docs/LSS/native-settlement.js), the
// strict write and the booked exchange from the compiled kernel docs/LSS/engine/lss.wasm (operations `repair` and
// `exchange` through docs/LSS/electric-field.js), after its digest is checked against the kernel receipt, and the
// face step from the Collider's ElectricField. The second weight is the Collider's commissioned work meter
// (docs/LSS/work-meter.js) on its own Level 202 transfer. The kernel is compiled from the registered electric law;
// this method shares no source text with pay_census.py, and the structure of its sphere loop follows
// premises/area_and_stress/pair_seam_kernel.mjs. Amplitudes are integers in halves, weights BigInt fractions, port
// pulses complex doubles from the cell frame written out below. The two assignments of the work meter are computed
// from loads by their definitions.
// Stops if a value differs from pay-census.json. Writes pay-census-kernel.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {readFile} from 'node:fs/promises';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const LSS = join(COLLIDER, 'docs/LSS');
const RELEASE = '20261203-electric-seams-v1', SEED = 2026120113, LMAX = 4;
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const MODULES = ['native-settlement.js', 'native-preparation.js', 'electric-field.js', 'work-meter.js', 'player-camera.js'];
const moduleDigests = Object.fromEntries(MODULES.map(m => [m, sha(readFileSync(join(LSS, m)))]));
const {nativeRegion, settle} = await import(pathToFileURL(join(LSS, 'native-settlement.js')).href);
const {materialTerms, ElectricField, rational} = await import(pathToFileURL(join(LSS, 'electric-field.js')).href);
const {runWorkMeter} = await import(pathToFileURL(join(LSS, 'work-meter.js')).href);
const {loadCamera} = await import(pathToFileURL(join(LSS, 'player-camera.js')).href);
const wasm = readFileSync(join(LSS, 'engine/lss.wasm')), receipt = JSON.parse(readFileSync(join(LSS, 'engine/module.json')));
if (sha(wasm) !== receipt.sha256) throw Error('kernel differs from its receipt');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const firstBytes = readFileSync(join(HERE, 'pay-census.json')), first = JSON.parse(firstBytes);
if (first.release !== RELEASE || first.seed !== SEED) throw Error('pay-census.json is for another run');

const LOAD = [0, 1, 1, 1, 1, 1, 2], FINE = [[0], [1, 2, 3, 4, 5], [6]], UP = 4, DOWN = 5, VAC = 0, DBL = 6;
const CHARGE = Array.from({length: 7}, (_, s) => kernel.electric_charge_thirds(s));
const gcd = (a, b) => {a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a;};
const fr = (n, d = 1n) => {n = BigInt(n); d = BigInt(d); if (d < 0n) {n = -n; d = -d;} const g = gcd(n, d) || 1n; return [n / g, d / g];};
const add = (x, y) => fr(x[0] * y[1] + y[0] * x[1], x[1] * y[1]);
const sub = (x, y) => add(x, [-y[0], y[1]]);
const mul = (x, y) => fr(x[0] * y[0], x[1] * y[1]);
const show = x => x[1] === 1n ? String(x[0]) : x[0] + '/' + x[1];
const same = (x, y) => JSON.stringify(x) === JSON.stringify(y);
const must = (test, why) => {if (!test) throw Error('method 2 differs from method 1: ' + why);};

// A configuration: stock per owner (Map), flux per seam key (Map of [n, d]), face values, marks, amplitude (integer).
const seamKey = (a, b) => a < b ? a + '-' + b : b + '-' + a;
function label(c, owners, seams) {
  return owners.map(o => c.stock.get(o)).join(',') + '|' + seams.map(s => show(c.flux.get(s))).join(',') + '|' +
    c.mag.map(show).join(',') + '|' + c.marks.join(',');
}
function strictWrite(c, a, b) {          // kernel `repair` on the seam (a, b), a < b: every term of the comparison
  const terms = materialTerms(kernel, 'repair', c.stock.get(a), c.stock.get(b)), key = seamKey(a, b);
  return terms.map(t => {
    const stock = new Map(c.stock); stock.set(a, t.left); stock.set(b, t.right);
    const flux = new Map(c.flux); flux.set(key, add(flux.get(key), fr(t.changeThirds)));
    return {stock, flux, mag: c.mag, marks: t.coin === null ? c.marks : [...c.marks, key + ':' + t.coin + ':' + t.collar],
      amp: c.amp * (terms.length === 4 ? t.amplitudeHalves : 1)};
  });
}
function exchange(c, a, b) {             // kernel `exchange` on the seam (a, b), a < b
  const [t] = materialTerms(kernel, 'exchange', c.stock.get(a), c.stock.get(b)), key = seamKey(a, b);
  const stock = new Map(c.stock); stock.set(a, t.left); stock.set(b, t.right);
  const flux = new Map(c.flux); flux.set(key, add(flux.get(key), fr(t.changeThirds)));
  return {...c, stock, flux};
}
const zOn = (configs, owner) => configs.map(c => c.stock.get(owner) === DOWN ? {...c, amp: -c.amp} : c);
function odd(mix, owners, seams, a, b) { // joint reading of the seam (a, b): odd-exchange probability, exact
  let total = [0n, 1n];
  for (const [share, configs] of mix) {
    const wave = new Map(configs.map(c => [label(c, owners, seams), c.amp]));
    let norm = 0n, overlap = 0n;
    for (const c of configs) {
      norm += BigInt(c.amp * c.amp);
      const other = wave.get(label(exchange(c, a, b), owners, seams));
      if (other !== undefined) overlap += BigInt(c.amp * other);
    }
    total = add(total, mul(share, fr(norm - overlap, 2n * norm)));
  }
  return total;
}
function sharpLaw(mix, owners, seams) {
  const law = new Map();
  for (const [share, configs] of mix) {
    const norm = configs.reduce((s, c) => s + BigInt(c.amp * c.amp), 0n);
    for (const c of configs) {
      const k = label(c, owners, seams);
      law.set(k, add(law.get(k) || [0n, 1n], mul(share, fr(BigInt(c.amp * c.amp), norm))));
    }
  }
  return JSON.stringify([...law].map(([k, v]) => [k, show(v)]).sort());
}
function budgetMean(mix, seams) {        // sum(E^2)/18 over the tracked seams, mean over the sharp words
  let total = [0n, 1n];
  for (const [share, configs] of mix) {
    const norm = configs.reduce((s, c) => s + BigInt(c.amp * c.amp), 0n);
    for (const c of configs) {
      let e2 = [0n, 1n];
      for (const s of seams) e2 = add(e2, mul(c.flux.get(s), c.flux.get(s)));
      total = add(total, mul(mul(share, fr(BigInt(c.amp * c.amp), norm)), mul(e2, [1n, 18n])));
    }
  }
  return total;
}

// ---------------------------------------------------------------- A. registered spheres from the seed
function sphere(level) {
  const region = nativeRegion({level}), s = settle(region), n = region.owners, {peers, back} = region;
  if (Number(region.seed) !== SEED) throw Error('the replay does not use the registered seed');
  const bonds = [], partner = new Map(), births = [], near = Array.from({length: n}, () => []);
  for (let a = 0; a < n; a++) for (let k = 0; k < 3; k++) {
    const b = peers[3 * a + k];
    if (a < b && (s.offered[a] >> k & 1) && (s.offered[b] >> back[3 * a + k] & 1)) {
      bonds.push([a, b]); near[a].push(b); near[b].push(a);
      if ((s.words[3 * a + k] >> 4) === 1) {births.push([a, b]); partner.set(a, b); partner.set(b, a);}
    }
  }
  const P = first.A_registered_spheres.find(x => x.level === level);
  must(same(births, P.births) && bonds.length === P.enrolled_bonds, 'births or bonds at level ' + level);
  const column = Object.fromEntries(P.cases.columns.map((name, i) => [name, i]));
  const cell = (q, name) => {if (!(name in column)) throw Error('pay-census.json has no column ' + name); return q[column[name]];};
  const complementary = owners => {       // bond assignment of the work meter: enrolled bonds joining a vacancy and a double
    let count = 0;
    for (const [x, y] of bonds) if (owners.has(x) || owners.has(y)) {
      const lx = owners.get(x) ?? s.load[x], ly = owners.get(y) ?? s.load[y];
      if ((lx === 0 && ly === 2) || (lx === 2 && ly === 0)) count++;
    }
    return count;
  };
  let cases = 0;
  for (const [a, b] of births) for (const m of [a, b]) for (const c of [...near[m]].sort((x, y) => x - y)) {
    if (c === a || c === b) continue;
    const owners = [...new Set([a, b, c, ...(partner.has(c) ? [partner.get(c)] : [])])].sort((x, y) => x - y);
    const pairs = []; for (const o of owners) {const p = partner.get(o); if (p !== undefined && o < p) pairs.push([o, p]);}
    const seams = [...new Set([...pairs.map(p => seamKey(...p)), seamKey(m, c)])].sort();
    const free = owners.filter(o => !partner.has(o));
    let fines = [[]]; for (const o of free) fines = fines.flatMap(f => FINE[s.load[o]].map(v => [...f, v]));
    const arms = {I: [], F: []};
    for (const fine of fines) {
      const stock = new Map(owners.map(o => [o, partner.has(o) ? FINE[s.home[o]][0] : fine[free.indexOf(o)]]));
      let configs = [{stock, flux: new Map(seams.map(k => [k, [0n, 1n]])), mag: [], marks: [], amp: 1}];
      for (const [x, y] of pairs) configs = configs.flatMap(cfg => strictWrite(cfg, x, y));
      arms.I.push([[1n, BigInt(fines.length)], configs]);
      arms.F.push([[1n, BigInt(fines.length)], zOn(configs, m)]);
    }
    const [lo, hi] = m < c ? [m, c] : [c, m];
    const after = Object.fromEntries(Object.entries(arms).map(([k, mix]) => [k, mix.map(([w, cf]) => [w, cf.map(x => exchange(x, lo, hi))])]));
    const loads = new Map([[m, s.load[m]], [c, s.load[c]]]), swapped = new Map([[m, s.load[c]], [c, s.load[m]]]);
    const site = x => [...x.values()].reduce((t, q) => t + (q - 1) ** 2, 0);
    const row = {
      pair: [a, b], member: m, neighbour: c,
      odd_before: [show(odd(arms.I, owners, seams, a, b)), show(odd(arms.F, owners, seams, a, b))],
      odd_after: [show(odd(after.I, owners, seams, a, b)), show(odd(after.F, owners, seams, a, b))],
      sharp_law_equal: sharpLaw(arms.I, owners, seams) === sharpLaw(arms.F, owners, seams) &&
        sharpLaw(after.I, owners, seams) === sharpLaw(after.F, owners, seams),
      weight_site: site(loads) - site(swapped), weight_bond: complementary(loads) - complementary(swapped),
      budget_change: show(sub(budgetMean(after.I, seams), budgetMean(arms.I, seams))),
      budget_equal: show(budgetMean(after.I, seams)) === show(budgetMean(after.F, seams)),
    };
    // per-arm lists of pay-census.json: I, F with the reversal on the lower address, F on the higher address, D
    const q = P.cases.rows.find(x => same(cell(x, 'pair'), row.pair) && cell(x, 'member') === m && cell(x, 'neighbour') === c);
    must(q, 'no case ' + [a, b, m, c]);
    const before = cell(q, 'pair_seam_odd_before'), afterwards = cell(q, 'pair_seam_odd_after'), reversed = m === a ? 1 : 2;
    must(before[0] === row.odd_before[0] && afterwards[0] === row.odd_after[0], 'joint reading at ' + [a, b, m, c]);
    must(before[reversed] === row.odd_before[1] && afterwards[reversed] === row.odd_after[1], 'joint reading of the reversed arm at ' + [a, b, m, c]);
    must(row.odd_before[1] === '0' && row.odd_after[1] === row.odd_after[0], 'reversed arm at ' + [a, b, m, c]);
    must(row.sharp_law_equal && cell(q, 'every_sharp_record_law_equal_in_all_arms') && row.budget_equal, 'sharp law at ' + [a, b, m, c]);
    const [weightSite, weightBond] = cell(q, 'registered_weight_change_half_units');
    must(weightSite === row.weight_site && weightBond === row.weight_bond,
      'weight at ' + [a, b, m, c] + ': ' + [row.weight_site, row.weight_bond]);
    must(cell(q, 'field_budget_mean_change_bench_units') === row.budget_change, 'field budget at ' + [a, b, m, c]);
    cases++;
  }
  must(cases === P.cases.rows.length, 'number of cases at level ' + level);
  return {level, births: births.length, outside_exchanges_compared: cases};
}

// ---------------------------------------------------------------- B. declared chart: all sequences to length LMAX
function declaredChart() {
  const owners = [0, 1, 2], seamList = [[0, 1], [0, 2], [1, 2]], seams = seamList.map(s => seamKey(...s));
  const step = (c, inverse) => {          // Collider face step on the sharp word of one term
    const field = new ElectricField(seamList, [[0, 1, 2]], seamList.map(([x, y]) => [x, y, rational(...c.flux.get(seamKey(x, y)))]));
    const face = [...field.faces.values()][0]; face.magnetic = rational(...c.mag[0]);
    field.step(rational(1, 3), inverse);
    const flux = new Map(seamList.map(([x, y]) => {const v = field.read(x, y); return [seamKey(x, y), [v.n, v.d]];}));
    const m = [...field.faces.values()][0].magnetic;
    return {...c, flux, mag: [[m.n, m.d]]};
  };
  const ops = [...seamList.map(s => ['exchange', s]), ...seamList.map(s => ['repair', s]), ['step', false], ['step', true]];
  const apply = (op, cfg) => op[0] === 'exchange' ? cfg.map(c => exchange(c, ...op[1])) :
    op[0] === 'repair' ? cfg.flatMap(c => strictWrite(c, ...op[1])) : cfg.map(c => step(c, op[1]));
  const census = {sequences: 0, equal_sharp_law: 0, odd: {}, reader: {}};
  const singles = {};
  const visit = (I, F, depth, trace) => {
    for (const op of ops) {
      const nI = apply(op, I), nF = apply(op, F);
      census.sequences++;
      if (sharpLaw([[[1n, 1n], nI]], owners, seams) === sharpLaw([[[1n, 1n], nF]], owners, seams)) census.equal_sharp_law++;
      const read = seamList.map(([x, y]) => [show(odd([[[1n, 1n], nI]], owners, seams, x, y)), show(odd([[[1n, 1n], nF]], owners, seams, x, y))]);
      const key = read[0][0] + ', ' + read[0][1];
      census.odd[key] = (census.odd[key] || 0) + 1;
      const who = seamList.filter((s, i) => read[i][0] !== read[i][1]).map(s => s.join('-'));
      const where = who.length ? who[0] : 'no seam';
      census.reader[where] = (census.reader[where] || 0) + 1;
      if (trace) trace[op[0] + ' ' + (op[0] === 'step' ? (op[1] ? 'True' : 'False') : '(' + op[1].join(', ') + ')')] = {I: read[0][0], F: read[0][1]};
      if (depth < LMAX) visit(nI, nF, depth + 1, null);
    }
  };
  for (let third = 0; third < 7; third++) for (const [left, right] of [[DBL, VAC], [VAC, DBL]]) {
    const start = {stock: new Map([[0, left], [1, right], [2, third]]), flux: new Map(seams.map(k => [k, [0n, 1n]])), mag: [[0n, 1n]], marks: [], amp: 1};
    const I = strictWrite(start, 0, 1), F = zOn(I, 0);
    const trace = left === DBL && (third === 0 || third === 4) ? {} : null;
    if (trace) singles['third stock ' + third + ', double at owner 0'] = trace;
    visit(I, F, 1, trace);
  }
  const P = first.B_declared_chart_sequences.census;
  must(census.sequences === P.sequences && census.equal_sharp_law === P.nodes_with_equal_sharp_law_in_all_arms, 'sequence census');
  must(same(Object.entries(census.odd).sort(), Object.entries(P.pair_seam_odd_I_and_F).sort()), 'joint readings of the sequences');
  must(same(Object.entries(census.reader).sort(), Object.entries(P.seam_whose_joint_reading_tells_the_arms_apart).sort()), 'seam that reads the arm');
  for (const [name, trace] of Object.entries(singles)) for (const [op, r] of Object.entries(trace)) {
    const q = first.B_declared_chart_sequences.single_operations[name][op].pair_seam_odd;
    must(q.I === r.I && q['F, reversal on 0'] === r.F, 'single operation ' + op);
  }
  return {census, single_operations: singles};
}

// ---------------------------------------------------------------- C. port pulses, complex doubles, own frame
function pulses() {
  // Weak frame of the twelve-port cell: the icosahedron vertices with the golden ratio replaced by its conjugate
  // (specification step 4: "the two oriented spectral frames"; joined_seam/current_epoch.py builds the same set).
  const g = (1 - Math.sqrt(5)) / 2, frame = [];
  for (const a of [1, -1]) for (const b of [g, -g]) frame.push([0, a, b], [a, b, 0], [b, 0, a]);
  const cx = (re, im = 0) => ({re, im}), cadd = (x, y) => cx(x.re + y.re, x.im + y.im), cmul = (x, y) => cx(x.re * y.re - x.im * y.im, x.re * y.im + x.im * y.re);
  const conj = x => cx(x.re, -x.im), abs2 = x => x.re * x.re + x.im * x.im;
  const values = {formed: new Set(), reversed: {}};
  let worst = 0;
  for (const v of frame) for (const sign of [1, -1]) {
    const n = Math.hypot(...v), [nx, ny, nz] = v.map(x => x / n), theta = -sign * Math.PI / 6;
    const c = cx(Math.cos(theta) - 1, Math.sin(theta));          // weak block: I + (exp(i theta) - 1)(1 + n.sigma)/2
    const U = [[cadd(cx(1), cmul(c, cx((1 + nz) / 2))), cmul(c, cx(nx / 2, -ny / 2))],
               [cmul(c, cx(nx / 2, ny / 2)), cadd(cx(1), cmul(c, cx((1 - nz) / 2)))]];      // rows and columns: upper, lower
    for (const member of [0, 1]) for (const [terms] of [[[[UP, DOWN, 3, 1], [DOWN, UP, 0, -1]]], [[[UP, DOWN, 0, 1], [DOWN, UP, -3, -1]]]]) {
      const got = {};
      for (const arm of ['I', 'F']) {
        const wave = new Map();
        for (const [x, y, f, a0] of terms) {
          const amp = arm === 'F' && x === DOWN ? -a0 : a0, old = member === 0 ? x : y;
          for (const turned of [UP, DOWN]) {
            const gain = CHARGE[turned] - CHARGE[old];
            const key = member === 0 ? [turned, y, f + gain] : [x, turned, f - gain];
            const u = U[turned === UP ? 0 : 1][old === UP ? 0 : 1];
            wave.set(key.join(','), cadd(wave.get(key.join(',')) || cx(0), cmul(cx(amp), u)));
          }
        }
        let overlap = cx(0);
        for (const [k, v2] of wave) {
          const [x, y, f] = k.split(',').map(Number), [t] = materialTerms(kernel, 'exchange', x, y);
          const other = wave.get([t.left, t.right, f + t.changeThirds].join(','));
          if (other) overlap = cadd(overlap, cmul(conj(other), v2));
        }
        got[arm] = (1 - overlap.re / 2) / 2;
      }
      const trU = cadd(U[0][0], U[1][1]), trZ = cadd(U[0][0], cx(-U[1][1].re, -U[1][1].im));
      worst = Math.max(worst, Math.abs(got.I - abs2(trU) / 4), Math.abs(got.F - abs2(trZ) / 4), Math.abs(got.I - (2 + Math.sqrt(3)) / 4));
      values.formed.add(got.I.toFixed(12));
      const k = (Math.abs(got.F) < 1e-13 ? 0 : got.F).toFixed(12); values.reversed[k] = (values.reversed[k] || 0) + 1;
    }
  }
  const P = first.C_port_pulses;
  must(worst < 1e-12 && Math.abs(P.pair_seam_odd_after_formed_float - (2 + Math.sqrt(3)) / 4) < 1e-12, 'pulse on the formed pair');
  const want = Object.entries(P.pair_seam_odd_after_reversed_floats).map(([name, x]) => [Number(x).toFixed(12), P.pair_seam_odd_after_reversed_counts[name]]).sort();
  const have = Object.entries(values.reversed).map(([k, v]) => [Number(k).toFixed(12), v]).sort();
  must(same(want, have), 'pulse on the reversed pair: ' + JSON.stringify(have));
  return {formed_after: [...values.formed], reversed_after_counts: values.reversed, largest_difference_from_closed_form: worst};
}

// ---------------------------------------------------------------- D. the strict-write adjoint and the three assignments
function adjoint() {
  const owners = [0, 1], seams = ['0-1'];
  const blank = {stock: new Map([[0, VAC], [1, DBL]]), flux: new Map([['0-1', [0n, 1n]]]), mag: [], marks: [], amp: 1};
  const w = strictWrite(blank, 0, 1), wf = zOn(w, 0);
  const inner = (x, y) => {const m = new Map(x.map(c => [label(c, owners, seams), c.amp])); return y.reduce((t, c) => t + (m.get(label(c, owners, seams)) || 0) * c.amp, 0);};
  const norm = inner(w, w);
  const coherent = {I: fr(inner(w, w) ** 2, norm * norm), F: fr(inner(w, wf) ** 2, norm * norm)};
  coherent.D = mul(add(coherent.I, coherent.F), [1n, 2n]);
  // link unread: the written matter vector against every sharp flux sector
  const unread = {};
  for (const [name, state] of [['I', w], ['F', wf]]) {
    let total = [0n, 1n];
    for (const f of new Set(state.map(c => show(c.flux.get('0-1'))))) {
      let overlap = 0;
      for (const c of state) if (show(c.flux.get('0-1')) === f)
        for (const d of w) if (d.stock.get(0) === c.stock.get(0) && d.stock.get(1) === c.stock.get(1) && same(d.marks, c.marks)) overlap += d.amp * c.amp;
      total = add(total, fr(overlap * overlap, norm * norm));
    }
    unread[name] = total;
  }
  unread.D = mul(add(unread.I, unread.F), [1n, 2n]);
  const P = first.D_strict_write_adjoint;
  must(show(coherent.I) === P.gap_spent_link_coherent_lift.I && show(coherent.F) === P.gap_spent_link_coherent_lift['F, reversal on 0'] &&
    show(coherent.D) === P.gap_spent_link_coherent_lift['D, on 0'], 'gap spent, link coherent');
  must(show(unread.I) === P.gap_spent_link_unread_registered_transducer.I && show(unread.F) === P.gap_spent_link_unread_registered_transducer['F, reversal on 0'] &&
    show(unread.D) === P.gap_spent_link_unread_registered_transducer['D, on 0'], 'gap spent, link unread');
  // means of the three assignments on the blank word, the formed and the reversed pair
  const mean = state => {
    const mix = [[[1n, 1n], state]], contrast = (LOAD[state[0].stock.get(0)] - LOAD[state[0].stock.get(1)]) ** 2;
    const site = (LOAD[state[0].stock.get(0)] - 1) ** 2 + (LOAD[state[0].stock.get(1)] - 1) ** 2;
    const collar = state[0].marks.length ? Number(state[0].marks[0].split(':')[2]) ** 2 : null;
    const blankForm = add(odd(mix, owners, seams, 0, 1), fr(8 * contrast));
    return {site, blankForm: show(blankForm), writtenForm: collar === null ? show(blankForm) : show(add([1n, 2n], fr(8 * collar)))};
  };
  const means = {blank: mean([blank]), I: mean(w), F: mean(wf)};
  const rows = P.balance_of_the_transposition;
  must(String(means.blank.site) === rows[0].mean_on_blank_vacancy_double && String(means.I.site) === rows[0].mean_on_formed_I, 'site means');
  must(means.blank.blankForm === rows[1].mean_on_blank_vacancy_double && means.I.blankForm === rows[1].mean_on_formed_I && means.F.blankForm === rows[1].mean_on_reversed_F, 'declared generator means');
  must(means.blank.writtenForm === rows[2].mean_on_blank_vacancy_double && means.I.writtenForm === rows[2].mean_on_formed_I && means.F.writtenForm === rows[2].mean_on_reversed_F, 'written form means');
  const gaps = {site_half_units: means.blank.site - means.I.site,
    declared_generator_exchange_units: show(sub(fr(65n, 2n), [1n, 1n])), written_form_exchange_units: '0'};
  must(String(gaps.site_half_units) === rows[0].gap_at_which_the_means_balance[0] && gaps.declared_generator_exchange_units === rows[1].gap_at_which_the_means_balance[0] &&
    rows[2].gap_at_which_the_means_balance[0] === '0', 'gaps at which the means balance');
  return {gap_spent_link_coherent: Object.fromEntries(Object.entries(coherent).map(([k, v]) => [k, show(v)])),
    gap_spent_link_unread: Object.fromEntries(Object.entries(unread).map(([k, v]) => [k, show(v)])), means, gap_at_which_the_means_balance: gaps};
}

// ---------------------------------------------------------------- the Collider's own work meter on its standard
async function colliderMeter() {
  const cameraBase = new URL(pathToFileURL(join(LSS, 'data')).href + '/');
  const camera = await loadCamera('face', {base: cameraBase, fetcher: async url => new Response(await readFile(url))});
  const read = settings => {
    const r = runWorkMeter(kernel, camera, settings);
    return {stages: r.readings.map(x => x.stage), rungs: r.readings.map(x => x.weightRung), field: r.readings.map(x => x.fieldEnergy),
      residual: r.readings.map(x => x.balanceResidual), commissioned: r.provenance.commissioned, nativeDonorRemovalEnergy: r.nativeDonorRemovalEnergy,
      manifest: r.source.manifestSha256, release: r.source.release};
  };
  const standard = read({}), other = read({coin: 1}), supplied = read({donorExcess: 3}), off = read({connected: false});
  if (standard.rungs[1] - standard.rungs[0] !== 2 || standard.rungs.at(-1) !== standard.rungs[0] || standard.residual.some(x => x !== 0))
    throw Error('the collider meter does not read its standard');
  if (off.rungs.some(x => x !== off.rungs[0])) throw Error('the disconnected meter moved');
  return {camera: camera.cameraSha256, readings: {standard, other_birth_branch: other, supplied_donor_energy_3: supplied, disconnected: off,
    note: 'The meter starts from one chosen branch of the strict write (work-meter.js L73-74), a sharp word of the pair.'}};
}

const meter = await colliderMeter();
const result = {release: RELEASE, seed: SEED, generated_by: 'pay_census_kernel.mjs',
  inputs: {kernel_lss_wasm_sha256: sha(wasm), kernel_electric_pin: receipt.electric_pin, collider_modules_sha256: moduleDigests,
    work_meter_camera_face_json_sha256: meter.camera, pay_census_json_sha256: sha(firstBytes)},
  A_registered_spheres: [sphere(1), sphere(2)], B_declared_chart_sequences: declaredChart(), C_port_pulses: pulses(),
  D_strict_write_adjoint: adjoint(), collider_work_meter: meter.readings};
console.log('A:', JSON.stringify(result.A_registered_spheres));
console.log('B:', JSON.stringify(result.B_declared_chart_sequences.census));
console.log('C:', JSON.stringify(result.C_port_pulses));
console.log('D:', JSON.stringify(result.D_strict_write_adjoint));
console.log('collider meter, standard rungs:', result.collider_work_meter.standard.rungs.join(' '), '| supplied donor energy 3:',
  result.collider_work_meter.supplied_donor_energy_3.rungs.join(' '), '| disconnected:', result.collider_work_meter.disconnected.rungs.join(' '));
console.log('method 2 (collider replay and compiled kernel) equals method 1 on every compared value');
// Compact JSON, as pay_census.py writes it: a value of at most WIDTH characters stays on one line, an object opens
// one key per line, plain values and items of at most SHORT characters share a line, and a row of a table has its
// own line.
const WIDTH = 150, ROW = 400, SHORT = 40;
const inline = v => v === null || typeof v !== 'object' ? JSON.stringify(v) :
  Array.isArray(v) ? '[' + v.map(inline).join(', ') + ']' :
  '{' + Object.entries(v).map(([k, x]) => JSON.stringify(k) + ': ' + inline(x)).join(', ') + '}';
function layout(value, depth = 0) {
  const text = inline(value);
  if (text.length <= WIDTH || value === null || typeof value !== 'object') return text;
  const pad = ' '.repeat(depth + 1), close = ' '.repeat(depth);
  if (!Array.isArray(value))
    return '{\n' + Object.entries(value).map(([k, x]) => pad + JSON.stringify(k) + ': ' + layout(x, depth + 1)).join(',\n') + '\n' + close + '}';
  const items = value.map(inline);
  let body = [];
  if (items.every((item, i) => value[i] === null || typeof value[i] !== 'object' || item.length <= SHORT)) {
    let line = '';
    for (const item of items) {
      if (line && line.length + item.length + 2 > WIDTH) {body.push(line); line = '';}
      line += (line ? ', ' : '') + item;
    }
    body.push(line);
  } else if (items.every(item => item.length <= ROW)) body = items;
  else body = value.map(item => layout(item, depth + 1));
  return '[\n' + body.map(part => pad + part).join(',\n') + '\n' + close + ']';
}
const plain = JSON.parse(JSON.stringify(result, (k, v) => v instanceof Set ? [...v] : v));
const text = layout(plain) + '\n';
if (!same(JSON.parse(text), plain)) throw Error('the layout changed a value');
writeFileSync(join(HERE, 'pay-census-kernel.json'), text);
