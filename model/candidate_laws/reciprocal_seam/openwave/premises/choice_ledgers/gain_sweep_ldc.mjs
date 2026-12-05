// Row 01 seam gain, first method: the Large Defect Collider replay.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/choice_ledgers/gain_sweep_ldc.mjs [COLLIDER]
// COLLIDER is a checkout of https://github.com/muellerberndt/large-defect-collider (default: the folder
// large-defect-collider beside the RER checkout). The script settles the complete Level 1 sphere from the
// registered seed with the Collider replay, takes every strict birth, applies the registered strict write and
// booked full exchanges (compiled kernel terms) with the seam gain g in {1, 1/2, 0, 2}, and reads closed cuts.
// Every gain-one copy is checked seam by seam against the registered ElectricField.compare.
// Writes gain-sweep-ldc.json beside this script.
import {createHash} from 'node:crypto';
import {readFile, writeFile} from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const LDC = path.resolve(process.argv[2] || path.join(RER, '..', 'large-defect-collider'));
const SOURCES = ['docs/LSS/native-settlement.js', 'docs/LSS/electric-field.js', 'docs/LSS/engine/lss.wasm'];
const digests = {};
for (const name of SOURCES) digests[name] = createHash('sha256').update(await readFile(path.join(LDC, name))).digest('hex');
const {nativeRegion, settle} = await import(pathToFileURL(path.join(LDC, SOURCES[0])).href);
const {ElectricField, materialTerms, rational, showFraction} = await import(pathToFileURL(path.join(LDC, SOURCES[1])).href);
const wasm = (await WebAssembly.instantiate(await readFile(path.join(LDC, SOURCES[2])))).instance.exports;
const OUT = new URL('./gain-sweep-ldc.json', import.meta.url);

// Declared before the run. Stock labels: 0 vacancy, 1-3 colours, 4 weak upper, 5 weak lower, 6 double.
const Q = [0, 1, 1, 1, 0, -3, -3];             // thirds of e (specification, electric seams)
const GAINS = [[1n, 1n], [1n, 2n], [0n, 1n], [2n, 1n]];
const ROUTE_HOPS = 3;                            // booked transfer to a stop three enrolled seams away

const r = (n, d = 1n) => rational(n, d);
const add = (a, b) => rational(a.n * b.d + b.n * a.d, a.d * b.d);
const mul = (a, b) => rational(a.n * b.n, a.d * b.d);
const eq = (a, b) => a.n === b.n && a.d === b.d;
const show = a => showFraction(a);
const inE = a => show(rational(a.n, a.d * 3n)); // thirds of e -> e

// 1. Settlement from the registered seed (release 20261203-electric-seams-v1, seed 2026120113).
const region = nativeRegion({level: 1});
const rows = settle(region);
const n = region.owners;
const census = {owners: n, seed: region.seed.toString(), strict: rows.strict, quiet: rows.quiet,
  abstained: rows.abstained, gateways: rows.gateways};

// 2. Enrolled seams: both owners offer the gateway.
const edges = [], nbr = Array.from({length: n}, () => []);
for (let i = 0; i < n; i++) for (let s = 0; s < 3; s++) {
  const j = region.peers[3 * i + s], t = region.back[3 * i + s];
  if ((rows.offered[i] >> s & 1) && (rows.offered[j] >> t & 1)) {
    nbr[i].push(j);
    if (i < j) edges.push([i, j]);
  }
}
// 3. Strict births from the settled records.
const births = [];
for (let i = 0; i < n; i++) if (rows.formed[i] === 2) {
  const j = region.peers[3 * i + rows.partner[i]];
  if (rows.home[i] === 2 && rows.home[j] === 0) births.push({double: i, vacancy: j});
}

function bfs(start, avoid = new Set()) {
  const dist = new Map([[start, 0]]), parent = new Map([[start, null]]), order = [start];
  for (let h = 0; h < order.length; h++) for (const y of [...nbr[order[h]]].sort((u, v) => u - v))
    if (!dist.has(y) && !avoid.has(y)) {dist.set(y, dist.get(order[h]) + 1); parent.set(y, order[h]); order.push(y);}
  return {dist, parent, order};
}

// Field with Gauss calibrated: solve outward divergence = charge on a spanning tree of each component.
function calibratedField(charge, root) {
  const field = new ElectricField(edges);
  const seen = new Set();
  for (const start of [root, ...Array.from({length: n}, (_, i) => i)]) {
    if (seen.has(start)) continue;
    const {order, parent} = bfs(start);
    order.forEach(x => seen.add(x));
    const sub = new Map(order.map(x => [x, r(charge.get(x) ?? 0)]));
    let total = r(0);
    for (const x of order) total = add(total, sub.get(x));
    if (total.n !== 0n) throw Error('Component of owner ' + start + ' is not neutral: ' + show(total));
    for (const x of [...order].reverse()) {
      const p = parent.get(x);
      if (p === null) continue;
      field.write(x, p, sub.get(x));            // outward reading of x toward its parent
      sub.set(p, add(sub.get(p), sub.get(x)));
    }
  }
  return field;
}
const divergence = (field, x) => nbr[x].reduce((sum, y) => add(sum, field.read(x, y)), r(0));
const gaussResiduals = (field, stocks) => {
  const out = {};
  for (let x = 0; x < n; x++) {
    const g = add(divergence(field, x), r(-Q[stocks.get(BigInt(x))]));
    if (g.n !== 0n) out[x] = inE(g);
  }
  return out;
};
const enclosedCharge = (stocks, regionSet) => [...regionSet].reduce((s, x) => s + Q[stocks.get(BigInt(x))], 0);

// One write with gain g on seam (a, b), using the registered term of the compiled kernel.
function gainWrite(field, stocks, op, a, b, branch, g) {
  const before = [stocks.get(BigInt(a)), stocks.get(BigInt(b))];
  const term = materialTerms(wasm, op, ...before)[branch];
  const prior = field.read(a, b);
  field.write(a, b, add(prior, mul(g, r(term.changeThirds))));
  stocks.set(BigInt(a), term.left); stocks.set(BigInt(b), term.right);
  return term;
}
function cloneField(field) {
  const copy = new ElectricField(edges);
  for (const [a, b] of edges) copy.write(a, b, field.read(a, b));
  return copy;
}

const results = [];
let registeredChecks = 0;
for (const birth of births) {
  const a = birth.double, b = birth.vacancy;
  // Route: shortest enrolled path from a avoiding b, to the smallest-key owner at ROUTE_HOPS.
  const fromA = bfs(a, new Set([b]));
  const far = [...fromA.dist].filter(([, d]) => d === ROUTE_HOPS).map(([x]) => x).sort((u, v) => u - v);
  const stop = far[0];
  const route = [stop];
  while (route[route.length - 1] !== a) route.push(fromA.parent.get(route[route.length - 1]));
  route.reverse();
  // Compensators: three colour stocks on the owners farthest from a (smallest keys), off the route.
  const all = bfs(a);
  const blocked = new Set([a, b, ...route, ...nbr[a], ...nbr[b], ...nbr[stop]]);
  const comps = [...all.dist].filter(([x]) => !blocked.has(x)).sort((u, v) => v[1] - u[1] || u[0] - v[0]).slice(0, 3).map(([x]) => x);
  // Spectators: every other owner holds a neutral stock (vacancy for home load 0, weak upper otherwise).
  const stocks0 = new Map();
  for (let x = 0; x < n; x++) stocks0.set(BigInt(x), rows.home[x] === 0 ? 0 : 4);
  stocks0.set(BigInt(a), 6); stocks0.set(BigInt(b), 0);
  comps.forEach(x => stocks0.set(BigInt(x), 1));
  const charge0 = new Map([...stocks0].map(([x, s]) => [Number(x), Q[s]]));
  const field0 = calibratedField(charge0, a);
  if (Object.keys(gaussResiduals(field0, stocks0)).length) throw Error('Calibration failed');

  const cuts = {endpoint_double: [a], endpoint_vacancy: [b], both_endpoints: [a, b]};
  const strictTerms = materialTerms(wasm, 'repair', 6, 0);
  const entry = {birth: {double: a, vacancy: b}, route, stop, compensators: comps,
    strict_terms: strictTerms.map(t => ({left: t.left, right: t.right, amplitude: t.amplitudeHalves / 2, coin: t.coin,
      outward_change_thirds: t.changeThirds})), gains: []};
  for (const [gn, gd] of GAINS) {
    const g = r(gn, gd), perGain = {gain: show(g), branches: []};
    for (let branch = 0; branch < strictTerms.length; branch++) {
      const field = cloneField(field0), stocks = new Map(stocks0);
      // Registered comparison at gain one, on a separate copy, must give identical seam values.
      const reference = cloneField(field0), refStocks = new Map(stocks0);
      const term = gainWrite(field, stocks, 'repair', a, b, branch, g);
      const read = (set, st, f) => ({cut: inE(f.enclosed(set)), enclosed: inE(r(enclosedCharge(st, set)))});
      const afterBirth = {};
      for (const [name, set] of Object.entries(cuts)) afterBirth[name] = read(set, stocks, field);
      const residualBirth = gaussResiduals(field, stocks);
      // Booked full exchanges along the route with the same gain.
      for (let k = 0; k + 1 < route.length; k++) gainWrite(field, stocks, 'exchange', route[k], route[k + 1], 0, g);
      const receivers = {near_birth_region: read([a, b], stocks, field), far_stop: read([stop], stocks, field)};
      const residualRoute = gaussResiduals(field, stocks);
      if (gn === gd) {
        reference.compare(wasm, 'repair', refStocks, a, b, branch);
        for (let k = 0; k + 1 < route.length; k++) reference.compare(wasm, 'exchange', refStocks, route[k], route[k + 1], 0);
        for (const [u, v] of edges) if (!eq(reference.read(u, v), field.read(u, v))) throw Error('Gain-one write differs from ElectricField.compare');
        registeredChecks++;
      }
      perGain.branches.push({branch, probability: show(r(BigInt(term.amplitudeHalves) ** 2n, 4n)),
        stocks_after_birth: [term.left, term.right], after_birth: afterBirth, gauss_residuals_after_birth_e: residualBirth,
        receivers_after_route: receivers, gauss_residuals_after_route_e: residualRoute});
    }
    entry.gains.push(perGain);
  }
  // Calibration controls on the first gain-one branch: (i) a different spanning tree (rooted at the stop)
  // and (ii) one added closed circulation.
  const controls = {};
  {
    const fieldB = calibratedField(charge0, stop);
    // A closed walk: a non-tree seam (u, v) of the BFS tree from a, then v up to a, then a down to u.
    const t = bfs(a), up = x => { const p = [x]; while (p[p.length - 1] !== a) p.push(t.parent.get(p[p.length - 1])); return p; };
    const chord = edges.find(([u, v]) => t.dist.has(u) && t.dist.has(v) && t.parent.get(u) !== v && t.parent.get(v) !== u);
    const fieldC = cloneField(field0);
    let walk = [];
    if (chord) {
      const [u, v] = chord;
      walk = [u, ...up(v), ...up(u).reverse().slice(1)];   // u, v, ..., a, ..., u
      for (let k = 0; k + 1 < walk.length; k++) fieldC.write(walk[k], walk[k + 1], add(fieldC.read(walk[k], walk[k + 1]), r(1)));
    }
    controls.closed_walk = walk;
    for (const [name, f] of [['tree_rooted_at_stop', fieldB], ['added_circulation', fieldC]]) {
      if (Object.keys(gaussResiduals(f, stocks0)).length) throw Error('control field not calibrated: ' + name);
      const initialDiff = edges.filter(([u, v]) => !eq(f.read(u, v), field0.read(u, v))).length;
      const stocks = new Map(stocks0);
      gainWrite(f, stocks, 'repair', a, b, 0, r(1));
      for (let k = 0; k + 1 < route.length; k++) gainWrite(f, stocks, 'exchange', route[k], route[k + 1], 0, r(1));
      controls[name] = {near_birth_region: inE(f.enclosed([a, b])), far_stop: inE(f.enclosed([stop])),
        endpoint_double: inE(f.enclosed([a])), endpoint_vacancy: inE(f.enclosed([b])),
        initial_seams_differing_from_base_field: initialDiff};
    }
  }
  entry.calibration_controls_branch0_gain1 = controls;
  results.push(entry);
}
const out = {schema: 'reciprocal-seam.choice-ledgers.gain-sweep-ldc.v1', release: '20261203-electric-seams-v1',
  seed: census.seed, level1_manifest_sha256: 'af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3',
  collider_file_sha256: digests, settlement_census: census, enrolled_seams: edges.length, route_hops: ROUTE_HOPS,
  charge_thirds: Q, gains: GAINS.map(([a, b]) => show(r(a, b))), registered_gain_one_copies_checked: registeredChecks,
  preparation: 'neutral spectators (vacancy for home load 0, weak upper otherwise); three colour stocks on the '
    + 'farthest owners outside every cut; field calibrated DE = rho on a spanning tree rooted at the double end',
  units: 'cut and enclosed readings in e; residuals G = DE - rho in e',
  births: results};
await writeFile(OUT, JSON.stringify(out, null, 1) + '\n');
for (const e of results) {
  console.log(`birth double ${e.birth.double} vacancy ${e.birth.vacancy}; route ${e.route.join('-')}; compensators ${e.compensators.join(',')}`);
  for (const g of e.gains) for (const br of g.branches) {
    const ab = br.after_birth, rv = br.receivers_after_route;
    console.log(`  g=${g.gain} br${br.branch} p=${br.probability} stocks ${br.stocks_after_birth}: cut[a]=${ab.endpoint_double.cut} (enc ${ab.endpoint_double.enclosed}) cut[b]=${ab.endpoint_vacancy.cut} (enc ${ab.endpoint_vacancy.enclosed}) cut[ab]=${ab.both_endpoints.cut} | route: near=${rv.near_birth_region.cut} (enc ${rv.near_birth_region.enclosed}) far=${rv.far_stop.cut} (enc ${rv.far_stop.enclosed}) | G=${JSON.stringify(br.gauss_residuals_after_route_e)}`);
  }
  console.log('  controls', JSON.stringify(e.calibration_controls_branch0_gain1));
}
console.log(JSON.stringify(census), 'enrolled seams', edges.length, 'gain-one registered checks', registeredChecks);
