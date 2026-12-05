// Second method for the port-vector readout, with the Large Defect Collider.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/premises/field_directions/collider_check.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
// Run port_rank.py first: this script compares its numbers with port-rank.json.
//
// Shares no code with port_rank.py:
//   wiring      the registered seed through the Collider's native-preparation.js and whole-sphere.js
//   face chart  an own tracer of the gateway slots
//   field step  the Collider's electric-field.js (BigInt rationals)
//   geometry    the Gram of the unit port vectors from port distances on the cell (1, 1/sqrt5, -1/sqrt5, -1),
//               no coordinates; the Collider's icosahedron vertices are checked to carry the same port labels
//   ranks       BigInt elimination over Q and Q(sqrt5); the vector rank is the rank of the Gram of the images
// The normal rank of this method is not computed geometrically: it is 1 exactly when the gateway sum has
// rank 1 and c^2 != 0. The geometric normal is computed in port_rank.py and independent_check.py.
// The one shared input is data: the archive's port chart (mouths) from level1-chart.json.
// Writes collider-check.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const RELEASE = '20261203-electric-seams-v1', SEED_NAME = 2026120113;
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const LSS = join(COLLIDER, 'docs/LSS');
const modules = ['native-preparation.js', 'whole-sphere.js', 'electric-field.js', 'sphere-frame.js', 'sphere-geometry.js', 'causal-set.js'];
const moduleDigests = Object.fromEntries(modules.map(m => [m, sha(readFileSync(join(LSS, m)))]));
const load = m => import(pathToFileURL(join(LSS, m)).href);
const prep = await load('native-preparation.js');
const sphere = await load('whole-sphere.js');
const {ElectricField, rational} = await load('electric-field.js');
const {sphereFrame} = await load('sphere-frame.js');

// ------------------------------------------------------------------ exact rationals {n, d} and a + b sqrt5
const gcd = (a, b) => { a = a < 0n ? -a : a; b = b < 0n ? -b : b; while (b) [a, b] = [b, a % b]; return a; };
const F = (n, d = 1n) => { n = BigInt(n); d = BigInt(d); if (d < 0n) { n = -n; d = -d; } const g = gcd(n, d) || 1n; return {n: n / g, d: d / g}; };
const fadd = (x, y) => F(x.n * y.d + y.n * x.d, x.d * y.d);
const fsub = (x, y) => F(x.n * y.d - y.n * x.d, x.d * y.d);
const fmul = (x, y) => F(x.n * y.n, x.d * y.d);
const fdiv = (x, y) => F(x.n * y.d, x.d * y.n);
const fz = x => x.n === 0n;
const fstr = x => x.d === 1n ? String(x.n) : x.n + '/' + x.d;
const ZERO = F(0n), ONE = F(1n);
const Q = (a, b = ZERO) => ({a, b});
const qadd = (x, y) => Q(fadd(x.a, y.a), fadd(x.b, y.b));
const qsub = (x, y) => Q(fsub(x.a, y.a), fsub(x.b, y.b));
const qmul = (x, y) => Q(fadd(fmul(x.a, y.a), fmul(F(5n), fmul(x.b, y.b))), fadd(fmul(x.a, y.b), fmul(x.b, y.a)));
const qinv = x => { const den = fsub(fmul(x.a, x.a), fmul(F(5n), fmul(x.b, x.b))); return Q(fdiv(x.a, den), fdiv(F(-x.b.n, x.b.d), den)); };
const qz = x => fz(x.a) && fz(x.b);
const qf = x => Q(x, ZERO);
const QZERO = Q(ZERO), QONE = Q(ONE);

// Row-reduced basis over a field given by its operations.
function echelon(rows, width, ops) {
  const basis = [];
  for (const input of rows) {
    let row = input.slice();
    for (const [pivot, vec] of basis) {
      if (!ops.zero(row[pivot])) { const k = row[pivot]; row = row.map((x, i) => ops.sub(x, ops.mul(k, vec[i]))); }
    }
    const pivot = row.findIndex(x => !ops.zero(x));
    if (pivot < 0) continue;
    const lead = row[pivot];
    basis.push([pivot, row.map(x => ops.div(x, lead))]);
    if (basis.length === width) break;
  }
  return basis.map(([, vec]) => vec);
}
const QOPS = {zero: fz, sub: fsub, mul: fmul, div: fdiv};
const Q5OPS = {zero: qz, sub: qsub, mul: qmul, div: (x, y) => qmul(x, qinv(y))};
const rankQ5 = (rows, width) => rows.length ? echelon(rows, width, Q5OPS).length : 0;

// ------------------------------------------------------------------ the cell: port distances and the unit Gram
const CELL_SEAMS = [[0, 1], [0, 5], [0, 7], [0, 10], [0, 11], [1, 5], [1, 7], [1, 8], [1, 9], [2, 3],
  [2, 4], [2, 6], [2, 10], [2, 11], [3, 4], [3, 6], [3, 8], [3, 9], [4, 5], [4, 9],
  [4, 11], [5, 9], [5, 11], [6, 7], [6, 8], [6, 10], [7, 8], [7, 10], [8, 9], [10, 11]];
{ // The Collider's icosahedron vertices carry the same port labels: adjacent ports have inner product 1/sqrt5.
  const v = sphereFrame.vertices, near = new Set(CELL_SEAMS.map(([p, q]) => p + '/' + q));
  for (let p = 0; p < 12; p++) for (let q = p + 1; q < 12; q++) {
    const dot = v[p][0] * v[q][0] + v[p][1] * v[q][1] + v[p][2] * v[q][2];
    if ((Math.abs(dot - 1 / Math.sqrt(5)) < 1e-12) !== near.has(p + '/' + q)) throw Error('port labels differ from the Collider frame');
  }
}
const DIST = Array.from({length: 12}, (_, i) => Array.from({length: 12}, (_, j) => i === j ? 0 : 9));
for (const [p, q] of CELL_SEAMS) DIST[p][q] = DIST[q][p] = 1;
for (let k = 0; k < 12; k++) for (let i = 0; i < 12; i++) for (let j = 0; j < 12; j++) DIST[i][j] = Math.min(DIST[i][j], DIST[i][k] + DIST[k][j]);
const GRAM_BY_DISTANCE = [Q(ONE), Q(ZERO, F(1n, 5n)), Q(ZERO, F(-1n, 5n)), Q(F(-1n))];

function cell(mouths) {
  const G3 = mouths.map(p => mouths.map(q => GRAM_BY_DISTANCE[DIST[p][q]]));
  const a = G3.map((row, i) => [...row, ...[0, 1, 2].map(j => i === j ? QONE : QZERO)]);
  let singular = false;
  for (let c = 0; c < 3 && !singular; c++) {
    let p = -1;
    for (let r = c; r < 3; r++) if (!qz(a[r][c])) { p = r; break; }
    if (p < 0) { singular = true; break; }
    [a[c], a[p]] = [a[p], a[c]];
    const lead = qinv(a[c][c]);
    a[c] = a[c].map(x => qmul(x, lead));
    for (let r = 0; r < 3; r++) if (r !== c && !qz(a[r][c])) { const k = a[r][c]; a[r] = a[r].map((x, i) => qsub(x, qmul(k, a[c][i]))); }
  }
  let c2 = QZERO; // c^2 = 1 / (1^T G3^-1 1), zero when the three ports are coplanar with the cell centre
  if (!singular) { let total = QZERO; for (const row of a) for (const x of row.slice(3)) total = qadd(total, x); c2 = qinv(total); }
  const kind = [DIST[mouths[0]][mouths[1]], DIST[mouths[0]][mouths[2]], DIST[mouths[1]][mouths[2]]].sort((x, y) => x - y);
  return {mouths, G3, c2, kind};
}
// Ranks of the port readout on a rational basis W of the reading space: Gram of the images W G3 W^T.
function portRanks(c, W) {
  const k = W.length;
  if (!k) return {vector: 0, normal: 0, in_plane: 0, seam_readings: 0, gateway_sum: 0};
  const sums = W.map(w => w.reduce(fadd, ZERO));
  const gram = [], plane = [];
  for (let i = 0; i < k; i++) {
    gram.push([]); plane.push([]);
    for (let j = 0; j < k; j++) {
      let m = QZERO;
      for (let s = 0; s < 3; s++) for (let t = 0; t < 3; t++) m = qadd(m, qmul(qf(fmul(W[i][s], W[j][t])), c.G3[s][t]));
      gram[i].push(m);
      plane[i].push(qsub(m, qmul(c.c2, qf(fmul(sums[i], sums[j])))));
    }
  }
  const sumRank = sums.some(x => !fz(x)) ? 1 : 0;
  return {vector: rankQ5(gram, k), normal: sumRank && !qz(c.c2) ? 1 : 0, in_plane: rankQ5(plane, k), seam_readings: k, gateway_sum: sumRank};
}

// ------------------------------------------------------------------ wiring from the seed, faces by an own tracer
const SEED = prep.registeredSeeds.sphere, LEVEL = 1, N = 80;
const offers = Array.from({length: N}, (_, i) => prep.offers(SEED, i));
const graph = [], ports = [];
for (let i = 0; i < N; i++) {
  graph.push([]); ports.push([]);
  for (let slot = 0; slot < 3; slot++) {
    const [peerBig, back] = sphere.portAt(LEVEL, BigInt(i), slot), peer = Number(peerBig);
    graph[i].push([peer, back]);
    if ((offers[i] >> slot & 1) && (offers[peer] >> back & 1)) ports[i].push([slot, peer]);
  }
}
const chartBytes = readFileSync(join(HERE, 'level1-chart.json')), rankBytes = readFileSync(join(HERE, 'port-rank.json'));
const chartFile = JSON.parse(chartBytes), py = JSON.parse(rankBytes);
const checks = {compared: 0, mismatches: 0, notes: []};
const same = (a, b, what) => { checks.compared++; if (JSON.stringify(a) !== JSON.stringify(b)) { checks.mismatches++; if (checks.notes.length < 20) checks.notes.push(what + ': ' + JSON.stringify(a) + ' vs ' + JSON.stringify(b)); } };
for (let i = 0; i < N; i++) {
  same(graph[i].map(x => x[0]), chartFile.neighbors[i], 'neighbors ' + i);
  same(graph[i].map(x => x[1]), chartFile.reverse[i], 'reverse ' + i);
  same(ports[i], chartFile.enrolled_ports[String(i)], 'enrolled ' + i);
}
const mouths = chartFile.mouths; // the archive's port chart (data)
const edgeKey = (a, b) => a < b ? a + '_' + b : b + '_' + a;
const seamsOf = prt => { const set = new Map(); prt.forEach((row, a) => row.forEach(([, b]) => set.set(edgeKey(a, b), a < b ? [a, b] : [b, a]))); return [...set.values()].sort((x, y) => x[0] - y[0] || x[1] - y[1]); };
const edges = seamsOf(ports);
function traceFaces(g, enrolledKeys) {
  const seen = new Set(), faces = [];
  for (let origin = 0; origin < g.length; origin++) for (let entry = 0; entry < 3; entry++) {
    let local = [origin, entry]; const start = local, face = [];
    while (!seen.has(local[0] + ':' + local[1])) {
      seen.add(local[0] + ':' + local[1]);
      const [a, s] = local; face.push(a);
      const [peer, reciprocal] = g[a][s];
      local = [peer, (reciprocal + 1) % 3];
    }
    if (face.length && local[0] === start[0] && local[1] === start[1] &&
        face.every((a, i) => enrolledKeys.has(edgeKey(a, face[(i + 1) % face.length])))) faces.push(face);
  }
  return faces;
}
const faces = traceFaces(graph, new Set(edges.map(([a, b]) => edgeKey(a, b))));
const faceId = f => [...f].sort((x, y) => x - y).join(',');
same(edges.length, py.chart.enrolled_seams, 'seam count');
same(faces.map(faceId).sort(), py.chart.faces.map(faceId).sort(), 'face sets');
const pyFace = new Map(py.chart.faces.map(f => [faceId(f), f]));
for (const f of faces) { const g = pyFace.get(faceId(f)), k = g.indexOf(f[0]); same(f, g.slice(k).concat(g.slice(0, k)), 'face orientation'); }

// ------------------------------------------------------------------ evolution with the Collider's field
const UNIT = 3n, STEP = rational(1n, 3n);
const loopFlux = face => face.map((a, i) => [a, face[(i + 1) % face.length], rational(UNIT)]);
function evolve(edgeList, faceList, initial, steps, magneticFace = null, h = STEP) {
  const field = new ElectricField(edgeList, faceList, initial);
  if (magneticFace) field.faces.get(magneticFace.map(BigInt).join(',')).magnetic = rational(UNIT);
  const snaps = [];
  for (let t = 0; t <= steps; t++) {
    const snap = new Map();
    for (const [a, b] of edgeList) snap.set(edgeKey(a, b), field.read(a, b));
    snaps.push(snap);
    if (t < steps) field.step(h);
  }
  return snaps;
}
const reading = (snap, r, prt) => { const w = [ZERO, ZERO, ZERO]; for (const [slot, peer] of prt[r]) { const v = snap.get(edgeKey(r, peer)); w[slot] = r < peer ? v : F(-v.n, v.d); } return w; };
function cycleBasis(nodeCount, edgeList) {
  const nbrs = Array.from({length: nodeCount}, () => []);
  for (const [a, b] of edgeList) { nbrs[a].push(b); nbrs[b].push(a); }
  const parent = new Array(nodeCount).fill(undefined), tree = new Set(); let components = 0;
  for (let root = 0; root < nodeCount; root++) {
    if (parent[root] !== undefined) continue;
    components++; parent[root] = null; const queue = [root];
    while (queue.length) { const a = queue.shift(); for (const b of nbrs[a].sort((x, y) => x - y)) if (parent[b] === undefined) { parent[b] = a; tree.add(edgeKey(a, b)); queue.push(b); } }
  }
  const up = a => { const path = [a]; while (parent[path.at(-1)] !== null) path.push(parent[path.at(-1)]); return path; };
  const basis = [];
  for (const [a, b] of edgeList) {
    if (tree.has(edgeKey(a, b))) continue;
    const pa = up(a), pb = up(b);
    while (pa.length > 1 && pb.length > 1 && pa.at(-2) === pb.at(-2)) { pa.pop(); pb.pop(); }
    const cycle = [a, ...pb, ...pa.slice(0, -1).reverse()];
    basis.push(cycle.slice(0, -1).map((x, i) => [x, cycle[i + 1], rational(UNIT)]));
  }
  if (basis.length !== edgeList.length - nodeCount + components) throw Error('cycle rank');
  return basis;
}

// ------------------------------------------------------------------ the published numbers of the row 29 record
const sourceLoop = [11, 9, 6, 7, 4, 8];
const row29 = {};
{
  const run = evolve(edges, faces, loopFlux(sourceLoop), 6);
  const inE = (a, b) => run.map(s => { const v = s.get(edgeKey(a, b)); return fstr(F(v.n, v.d * 3n)); });
  row29['5->21'] = inE(5, 21); row29['2->5'] = inE(2, 5);
  same(row29['5->21'], py.row_29_record.receivers['5->21'], 'receiver 5->21');
  same(row29['2->5'], py.row_29_record.receivers['2->5'], 'receiver 2->5');
}

// ------------------------------------------------------------------ ranks and first readings on a chart
const FAMILIES = ['all', 'all_t0', 'propagating', 'remote_loops', 'magnetic'];
const RANKS = ['vector', 'normal', 'in_plane', 'seam_readings', 'gateway_sum'];
function analyse({nodeCount, edgeList, faceList, loops, steps, fullSpace, magnetic, readerPorts, cells, receivers}) {
  const launches = [];
  if (fullSpace) for (const flux of cycleBasis(nodeCount, edgeList)) launches.push({kind: 'cycle', run: evolve(edgeList, faceList, flux, steps)});
  for (const face of loops) launches.push({kind: 'loop', face, run: evolve(edgeList, faceList, loopFlux(face), steps)});
  if (magnetic) for (const face of loops) launches.push({kind: 'magnetic', face, run: evolve(edgeList, faceList, [], steps, face)});
  let divergences = 0;
  for (const {run} of launches) for (const snap of run) {
    const div = new Map();
    for (const [a, b] of edgeList) { const v = snap.get(edgeKey(a, b)); div.set(a, fadd(div.get(a) ?? ZERO, v)); div.set(b, fsub(div.get(b) ?? ZERO, v)); }
    for (const v of div.values()) if (!fz(v)) divergences++;
  }
  const perReceiver = {};
  for (const r of receivers) {
    const rows = Object.fromEntries(FAMILIES.map(k => [k, []]));
    for (const launch of launches) {
      const kinds = ['all'];
      if (launch.kind === 'loop') { kinds.push('propagating'); if (!launch.face.includes(r)) kinds.push('remote_loops'); }
      if (launch.kind === 'magnetic') kinds.push('magnetic');
      launch.run.forEach((snap, t) => {
        let w = reading(snap, r, readerPorts);
        if (w.every(fz)) return;
        const scale = F(9n ** BigInt(t));
        w = w.map(x => fmul(x, scale));
        for (const k of kinds) rows[k].push(w);
        if (t === 0) rows.all_t0.push(w);
      });
    }
    perReceiver[r] = Object.fromEntries(FAMILIES.map(k => [k, portRanks(cells[r], echelon(rows[k], 3, QOPS))]));
  }
  // first readings at the three-gateway receivers, for every face circulation
  const three = receivers.filter(r => readerPorts[r].length === 3);
  const first = {pairs: 0, pairs_with_a_response: 0, pairs_never_reached: 0, pairs_where_the_gateway_sum_responds: 0, byCount: {}, patterns: {}};
  for (const launch of launches) {
    if (launch.kind !== 'loop') continue;
    for (const r of three) {
      first.pairs++;
      const series = launch.run.map(snap => reading(snap, r, readerPorts));
      const t1 = series.findIndex(w => !w.every(fz));
      if (t1 < 0) { first.pairs_never_reached++; continue; }
      first.pairs_with_a_response++;
      const w = series[t1], count = w.filter(x => !fz(x)).length;
      const key = JSON.stringify({relation: launch.face.includes(r) ? 'on_loop' : 'remote', gateways_reading_at_the_first_step: count,
        sum: fz(w.reduce(fadd, ZERO)) ? 'zero_sum' : 'nonzero_sum'});
      first.patterns[key] = (first.patterns[key] ?? 0) + 1;
      first.byCount[count] = (first.byCount[count] ?? 0) + 1;
      if (series.some(x => !fz(x.reduce(fadd, ZERO)))) first.pairs_where_the_gateway_sum_responds++;
    }
  }
  return {launches: launches.length, divergences, perReceiver, first};
}
const census = (perReceiver, prt, family, owners) => {
  const table = new Map();
  for (const r of owners) {
    const x = perReceiver[r][family], key = [prt[r].length, ...RANKS.map(k => x[k])].join(',');
    table.set(key, (table.get(key) ?? 0) + 1);
  }
  return [...table].map(([key, receivers]) => { const k = key.split(',').map(Number); return {enrolled_gateways: k[0], vector: k[1], normal: k[2], in_plane: k[3], seam_readings: k[4], gateway_sum: k[5], receivers}; });
};
const byClass = (perReceiver, family, cells, owners) => {
  const table = new Map();
  for (const r of owners) {
    const x = perReceiver[r][family], key = [...cells[r].kind, ...RANKS.map(k => x[k])].join(',');
    table.set(key, (table.get(key) ?? 0) + 1);
  }
  return [...table].map(([key, receivers]) => { const k = key.split(',').map(Number); return {mouth_class: k.slice(0, 3), vector: k[3], normal: k[4], in_plane: k[5], seam_readings: k[6], gateway_sum: k[7], receivers}; });
};
const sorted = t => t.map(x => JSON.stringify(x)).sort();
const firstSummary = f => ({pairs: f.pairs, pairs_with_a_response: f.pairs_with_a_response, pairs_never_reached: f.pairs_never_reached,
  pairs_where_the_gateway_sum_responds: f.pairs_where_the_gateway_sum_responds,
  pairs_by_gateways_reading_at_the_first_step: Object.fromEntries(Object.entries(f.byCount).sort()),
  first_step_patterns: Object.entries(f.patterns).map(([k, pairs]) => ({...JSON.parse(k), pairs})).sort((x, y) => JSON.stringify(x) < JSON.stringify(y) ? -1 : 1)});
const sameFirst = (mine, theirs, what) => {
  const a = firstSummary(mine);
  for (const key of ['pairs', 'pairs_with_a_response', 'pairs_never_reached', 'pairs_where_the_gateway_sum_responds', 'pairs_by_gateways_reading_at_the_first_step'])
    same(a[key], theirs[key], what + ' ' + key);
  same(sorted(a.first_step_patterns), sorted(theirs.first_step_patterns), what + ' first-step patterns');
  return a;
};

const cells = mouths.map(cell);
const all = Array.from({length: N}, (_, i) => i), three = all.filter(r => ports[r].length === 3);
const main = analyse({nodeCount: N, edgeList: edges, faceList: faces, loops: faces, steps: 40, fullSpace: true, magnetic: true, readerPorts: ports, cells, receivers: all});
same(main.divergences, py.registered.owner_readings_with_a_nonzero_divergence, 'nonzero divergences');
const columns = py.registered.owner_ranks.columns;
for (const r of all) {
  const mine = columns.map(c => { const [fam, k] = c.split('.'); return main.perReceiver[r][fam][k]; });
  same(mine, py.registered.owner_ranks.rows[r], 'ranks of owner ' + r);
}
for (const fam of FAMILIES) same(sorted(census(main.perReceiver, ports, fam, all)), sorted(py.registered.rank_census[fam]), 'census ' + fam);
const mainFirst = sameFirst(main.first, py.registered.first_readings, 'registered first readings');

// ------------------------------------------------------------------ planted radial channel
const pEdges = [...edges, ...edges.map(([a, b]) => [a + N, b + N]), ...all.map(a => [a, a + N])];
const vertical = edges.map(([a, b]) => [a, b, b + N, a + N]);
const pFaces = [...faces, ...faces.map(f => f.map(a => a + N)), ...vertical];
const TP = 12, pl = py.control_planted_radial;
const plantedFull = analyse({nodeCount: 2 * N, edgeList: pEdges, faceList: pFaces, loops: faces, steps: TP, fullSpace: true, magnetic: false, readerPorts: ports, cells, receivers: all});
const plantedVertical = analyse({nodeCount: 2 * N, edgeList: pEdges, faceList: pFaces, loops: vertical, steps: TP, fullSpace: false, magnetic: false, readerPorts: ports, cells, receivers: all});
same(plantedFull.divergences + plantedVertical.divergences, 0, 'planted divergences');
same(sorted(census(plantedFull.perReceiver, ports, 'all', all)), sorted(pl.complete_launch_space.rank_census_all), 'planted census, complete space');
same(sorted(byClass(plantedFull.perReceiver, 'all', cells, three)), sorted(pl.complete_launch_space.three_gateway_receivers_by_mouth_class), 'planted by class, complete space');
same(sorted(byClass(plantedFull.perReceiver, 'propagating', cells, three)), sorted(pl.registered_source_faces.three_gateway_receivers_by_mouth_class), 'planted by class, registered faces');
sameFirst(plantedFull.first, pl.registered_source_faces.first_readings, 'planted, registered faces');
same(sorted(census(plantedVertical.perReceiver, ports, 'remote_loops', all)), sorted(pl.planted_faces.rank_census_remote_loops), 'planted census, planted faces');
same(sorted(byClass(plantedVertical.perReceiver, 'remote_loops', cells, three)), sorted(pl.planted_faces.three_gateway_receivers_by_mouth_class_remote), 'planted by class, planted faces');
const plantedFirst = sameFirst(plantedVertical.first, pl.planted_faces.first_readings, 'planted faces');

const out = {
  release: RELEASE, seed: SEED_NAME,
  method: 'Collider wiring from the registered seed, own face tracer, Collider ElectricField, Gram route in Q(sqrt5); '
    + 'normal rank set from the gateway sum and c^2',
  inputs_sha256: {'level1-chart.json': sha(chartBytes), 'port-rank.json': sha(rankBytes)},
  collider_modules_sha256: moduleDigests,
  chart: {owners: N, enrolled_seams: edges.length, intact_faces: faces.length},
  row_29_record: row29,
  registered: {launches: main.launches, steps: 40, nonzero_owner_divergences: main.divergences,
    rank_census_all: census(main.perReceiver, ports, 'all', all),
    owners_whose_step_zero_ranks_equal_their_ranks_through_closure: all.filter(r =>
      JSON.stringify(main.perReceiver[r].all_t0) === JSON.stringify(main.perReceiver[r].all)).length,
    owners_with_normal_rank_zero_in_every_family: all.filter(r => FAMILIES.every(f => main.perReceiver[r][f].normal === 0)).length,
    first_readings: mainFirst},
  planted: {seams: pEdges.length, faces: pFaces.length, steps: TP,
    complete_launch_space_by_mouth_class: byClass(plantedFull.perReceiver, 'all', cells, three),
    planted_faces_first_readings: plantedFirst},
  comparison_with_port_rank: checks,
};
let text = JSON.stringify(out, null, 1);
for (const [l, r] of [['[', ']'], ['{', '}']]) {
  const pattern = new RegExp('\\' + l + '\\n\\s*([^\\[\\]{}\\n]*(?:,\\n\\s*[^\\[\\]{}\\n]*)*)\\n\\s*\\' + r, 'g');
  text = text.replace(pattern, (_, inner) => l + inner.split(/,\n\s*/).join(', ') + r);
}
writeFileSync(join(HERE, 'collider-check.json'), text + '\n');
console.log(JSON.stringify({chart: out.chart, row_29_record: out.row_29_record, registered: out.registered, planted: out.planted, comparison_with_port_rank: checks}, null, 1));
if (checks.mismatches) process.exitCode = 1;
