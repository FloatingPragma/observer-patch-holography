// E21-A of the row 21 solution: a race of three channels on one observer's hand, on the complete Level 6
// sphere with every gateway enrolled and with the registered gateway offers.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/race.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// Channels, each read in the row of observer A (the first station):
//   J   the journal first receipt (causalSet of the collider, all consultations)
//   M   a neutral stock moved by booked full exchanges of the compiled kernel (M1: one exchange per
//       appointment, M2: one exchange on alternate appointments)
//   F   a pulse of the seam field released by a booked circuit around the faces that pass the launching
//       owner, on a declared face chart, step and calendar; read at the envelope peak and by the phase delay
//       of a declared carrier, and as the first nonzero reading in whole numbers
// The face chart, the step, the calendar of face steps per committed record, the carrier and the hands are
// declarations (README.md, "The test"). Writes race.json beside this file and prints a summary.
import {writeFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
import {loadCollider, gateways, seamTable, traceRings, ringChart, walkChart, FloatField, IntegerField, facesThrough,
  narrowband, harmonics, fit, round, compact, NONE, DRAWS, RELEASE, MANIFEST_SHA256} from './lib.mjs';

const collider = await loadCollider(process.argv[2]);
const {rulerSphere, gatewaysFrom, chooseStations, firstReceiptRanges, readChains, chainRangesSquared, flatChart, bearingHarmonics, screenLayout} = collider.rulers;
const {wiringFromPorts, causalSet} = collider.causal, {materialTerms} = collider.electric;

// ------------------------------------------------------------------ declarations
const LEVEL = 6, REACH = 25, COUNT = 25, APART = 6, DRAW = 0, CHAINS = [120, 200];
const WINDOW = 160;                              // records of the launching observer per launch
const CARRIER_PERIOD = 16, OMEGA = 2 * Math.PI / CARRIER_PERIOD, SIGMA = 8;
const TURNAROUND = {J: 0, M: 1, F: 64};          // records on the reflector's hand
const FLOORS = [[1, 1000], [1, 9]];              // detector floors of the row 29 record, in units of e
const PLANT = {weight: 0.8, rings: 36};
const HAND_PHASE_PER_RECORD = (5 - Math.sqrt(5)) / 2 * Math.PI / 6; // radians of the port-zero hand per own record
const RATE_DIFFERENCE = 0.01;                    // a difference of hand rates, for the size of its effect
const offsetsOf = (stations, draw) => stations.map((a, i) => { // each hand has a zero of its own
  let state = (a * 2654435761 + 97 * draw + 20261206) >>> 0;
  state = Math.imul(state ^ state >>> 15, 2246822519) + 0x9e3779b9 | 0;
  return i === 0 && draw === 0 ? 0 : (state >>> 0) % 1000 - 500;
});

// ------------------------------------------------------------------ helpers
function clusters(chart, seams) {
  const facesOfSeam = Array.from({length: seams.count}, () => []);
  for (let f = 0; f < chart.faces; f++) for (let q = chart.start[f]; q < chart.start[f + 1]; q++) facesOfSeam[chart.seam[q]].push(f);
  const label = new Int32Array(chart.faces).fill(NONE), sizes = [];
  for (let f = 0; f < chart.faces; f++) {
    if (label[f] !== NONE) continue;
    const stack = [f]; label[f] = sizes.length; let size = 0;
    while (stack.length) {
      const x = stack.pop(); size++;
      for (let q = chart.start[x]; q < chart.start[x + 1]; q++) for (const y of facesOfSeam[chart.seam[q]]) if (label[y] === NONE) { label[y] = sizes.length; stack.push(y); }
    }
    sizes.push(size);
  }
  chart.facesOfSeam = facesOfSeam;
  return {label, sizes};
}
// Greatest eigenvalue of C^T C by power iteration. The face step of size h is stable when h^2 lambda < 4.
function greatestCurl(chart, seams, iterations = 600) {
  const {start, seam, sign, faces} = chart, E = new Float64Array(seams.count);
  let x = Float64Array.from({length: faces}, (_, i) => Math.cos(1.7 * i + .3)), lambda = 0;
  for (let it = 0; it < iterations; it++) {
    E.fill(0);
    for (let f = 0; f < faces; f++) for (let q = start[f]; q < start[f + 1]; q++) E[seam[q]] += sign[q] * x[f];
    const y = new Float64Array(faces); let norm = 0, dot = 0, xx = 0;
    for (let f = 0; f < faces; f++) { let c = 0; for (let q = start[f]; q < start[f + 1]; q++) c += sign[q] * E[seam[q]]; y[f] = c; norm += c * c; dot += x[f] * c; xx += x[f] * x[f]; }
    lambda = dot / xx; norm = Math.sqrt(norm); for (let f = 0; f < faces; f++) x[f] = y[f] / norm;
  }
  return lambda;
}
// The seams of one parallel family around the centre: family 0 is that of the centre's slot-0 gateway, and
// along the walk of a six-ring the family rises by one per seam, so opposite seams share a family.
function plantWeights(g, seams, chart, centre, {weight, rings}) {
  const family = new Int8Array(seams.count).fill(-1), depth = new Int32Array(chart.faces).fill(NONE), w = new Float64Array(seams.count).fill(1);
  const first = chart.faceOfDart[3 * centre], queue = [first]; let conflicts = 0, planted = 0;
  const assign = (f, position, value) => {
    const walk = chart.walks[f];
    walk.forEach((dart, q) => {
      const id = seams.seamOf[dart], fam = ((value + q - position) % 3 + 3) % 3;
      if (family[id] === -1) family[id] = fam; else if (family[id] !== fam) conflicts++;
    });
  };
  if (chart.walks[first].length !== 6) throw Error('The centre lies on a ring of five.');
  depth[first] = 0; assign(first, chart.walks[first].indexOf(3 * centre), 0);
  for (let head = 0; head < queue.length; head++) {
    const f = queue[head];
    if (depth[f] === rings) continue;
    for (const dart of chart.walks[f]) {
      const reverse = 3 * g.peers[dart] + g.back[dart], other = chart.faceOfDart[reverse];
      if (other === NONE || depth[other] !== NONE || chart.walks[other].length !== 6) continue;
      depth[other] = depth[f] + 1; assign(other, chart.walks[other].indexOf(reverse), family[seams.seamOf[dart]]); queue.push(other);
    }
  }
  for (let id = 0; id < seams.count; id++) if (family[id] === 0) { w[id] = weight; planted++; }
  return {w, planted, conflicts, ringsAssigned: queue.length};
}
// Channel F from every station: narrowband delays on typed arrays and first nonzero readings in whole numbers.
function fieldRuns(prep, chart, {p = 3, stepsPerRecord = 1, weight = null, curl = true, front = true, launchers = null} = {}) {
  const {g, seams, stations} = prep, m = stations.length, group = new Float64Array(m * m).fill(NaN), phase = new Float64Array(m * m).fill(NaN);
  const frontAt = new Int32Array(m * m).fill(NONE), read = new Uint8Array(m * m), edge = new Uint8Array(m * m), launched = new Uint8Array(m), facesLaunched = new Int32Array(m);
  const floorAt = FLOORS.map(() => new Int32Array(m * m).fill(NONE)), raw = new Float64Array(m * m), frontSize = new Float64Array(m * m).fill(NaN), late = new Uint8Array(m * m);
  const float = new FloatField(seams, chart, {h: 1 / p, weight, curl}), slots = stations.map(a => [0, 1, 2].filter(s => g.peers[3 * a + s] !== NONE));
  const mark = clusters(chart, seams), own = new Float64Array(m * (WINDOW + 1));
  for (let i = 0; i < m; i++) {
    if (launchers && !launchers.includes(i)) continue;
    const faces = facesThrough(chart, stations[i]); facesLaunched[i] = faces.length;
    if (!faces.length) continue;
    launched[i] = 1;
    // Typed arrays: the record of every station's gateways, one sample per record of the calendar.
    float.reset(); for (const f of faces) float.launch(f);
    const series = stations.map((_, j) => slots[j].map(() => new Float64Array(WINDOW + 1)));
    const sample = n => stations.forEach((b, j) => slots[j].forEach((s, k) => { const id = seams.seamOf[3 * b + s]; series[j][k][n] = (b < g.peers[3 * b + s] ? 1 : -1) * float.E[id]; }));
    sample(0);
    for (let n = 1; n <= WINDOW; n++) { for (let k = 0; k < stepsPerRecord; k++) float.step(); sample(n); }
    for (let n = 0; n <= WINDOW; n++) { let greatest = 0; for (const w of series[i]) greatest = Math.max(greatest, Math.abs(w[n])); own[i * (WINDOW + 1) + n] = greatest; }
    for (let j = 0; j < m; j++) {
      if (j === i || !slots[j].length) continue;
      // The launch itself loads seams. A reading is the change after the launch.
      const changes = series[j].map(w => w.map(v => v - w[0]));
      if (!changes.some(w => w.some(v => v !== 0))) continue;
      read[i * m + j] = 1;
      // Greatest change, and the first record at which a change reaches a detector floor (thirds of e).
      for (let n = 1; n <= WINDOW; n++) {
        let greatest = 0; for (const w of changes) greatest = Math.max(greatest, Math.abs(w[n]));
        raw[i * m + j] = Math.max(raw[i * m + j], greatest);
        FLOORS.forEach(([a, b], k) => { if (floorAt[k][i * m + j] === NONE && greatest >= 3 * a / b) floorAt[k][i * m + j] = n; });
      }
      const reading = narrowband(changes, {omega: OMEGA, sigma: SIGMA});
      if (reading.atTheEdge) { edge[i * m + j] = 1; late[i * m + j] = 1; continue; }
      if (reading.reached) { group[i * m + j] = reading.group; phase[i * m + j] = reading.phaseDelay; if (reading.peakRecord > .75 * WINDOW) late[i * m + j] = 1; }
    }
    // Whole numbers: the first record at which a gateway of the station reads a change that is not zero.
    if (front && curl) {
      const whole = new IntegerField(seams, chart, {p}); for (const f of faces) whole.launch(f);
      const home = new Set(faces.map(f => mark.label[f])), start = stations.map((b, j) => slots[j].map(s => whole.e.get(seams.seamOf[3 * b + s]) ?? 0n));
      // A station can be reached when one of its seams lies on a face of a cluster of the launch.
      const can = stations.map((b, j) => j !== i && slots[j].some(s => chart.facesOfSeam[seams.seamOf[3 * b + s]].some(f => home.has(mark.label[f]))));
      let waiting = can.filter(Boolean).length;
      const limit = chart.name === 'ring' && !prep.complete ? WINDOW : 48;
      for (let n = 1; n <= limit && waiting; n++) {
        for (let k = 0; k < stepsPerRecord; k++) whole.step();
        const scale = BigInt(p * p) ** BigInt(n * stepsPerRecord);
        stations.forEach((b, j) => {
          if (!can[j] || frontAt[i * m + j] !== NONE) return;
          let size = 0;
          slots[j].forEach((s, k) => { const change = (whole.e.get(seams.seamOf[3 * b + s]) ?? 0n) - start[j][k] * scale; if (change !== 0n) size = Math.max(size, Math.abs(Number(change) / Number(scale))); });
          if (size > 0) { frontAt[i * m + j] = n; frontSize[i * m + j] = size; waiting--; }
        });
      }
    }
  }
  return {group, phase, frontAt, read, edge, launched, facesLaunched, own, clusters: mark, floorAt, raw, frontSize, late};
}

// ------------------------------------------------------------------ one preparation
function prepare(complete) {
  const model = rulerSphere({level: LEVEL, complete}), g = gateways(collider, model), seams = seamTable(g);
  const stations = chooseStations(model, {reach: REACH, count: COUNT, apart: APART, draw: DRAW}), m = stations.length;
  const first = firstReceiptRanges(model, stations), distance = stations.map(a => gatewaysFrom(model, a));
  const chains = {};
  for (const T of CHAINS) {
    const read = readChains(model, stations, {versions: T, reach: REACH}), squared = chainRangesSquared(read.logWeight, m), chart = flatChart(squared, m);
    chains[T] = {read, range: Float64Array.from(squared, Math.sqrt), chart};
  }
  const rings = traceRings(g);
  return {complete, model, g, seams, stations, m, first, distance, chains, charts: {ring: ringChart(g, seams, rings), walk: walkChart(g, seams)}};
}
const bearing = (prep, T, i, j) => { const [x, y] = prep.chains[T].chart.coordinates; return Math.atan2(y[j] - y[i], x[j] - x[i]); };
const rowPairs = m => { const row = []; for (let j = 1; j < m; j++) row.push([0, j]); return row; };
const allPairs = m => { const all = []; for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) all.push([i, j]); return all; };

// Channel J in the engine's journal order, for the row of the first station.
function journalRow(prep) {
  const {model, stations, first, m} = prep, {peers, owners: n} = model;
  const ports = Array.from({length: n}, (_, i) => [0, 1, 2].filter(s => peers[3 * i + s] !== NONE).map(s => [s, peers[3 * i + s]]));
  const wiring = wiringFromPorts({ports});
  let far = 0; for (let j = 1; j < m; j++) far = Math.max(far, first[j]);
  const set = causalSet(wiring, stations[0], {tip: 2 * far, rule: 'consultations'});
  if (set.tip !== 2 * far) throw Error('The journal of A ends before the last return.');
  const rows = [];
  for (let j = 1; j < m; j++) {
    let reception = NONE;
    for (let u = 0; u <= 2 * far && reception === NONE; u++) { const x = set.id(stations[j], u); if (x !== NONE && set.since[x]) reception = u; }
    rows.push({reception, back: reception === NONE ? NONE : set.firstTip[set.id(stations[j], reception)]});
  }
  return {rows, records: set.size, tip: set.tip};
}
// Channel M: one neutral stock moved by booked exchanges of the compiled kernel along the suppliers' route.
function tagRuns(prep) {
  const {model, stations, distance, m} = prep, {peers} = model, bookings = new Int32Array(m * m);
  let exchanges = 0;
  for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) {
    if (i === j) continue;
    const to = distance[j], stocks = new Map([[stations[i], 4]]);
    let here = stations[i], count = 0;
    while (here !== stations[j]) {
      let next = NONE;
      for (let s = 0; s < 3 && next === NONE; s++) { const b = peers[3 * here + s]; if (b !== NONE && to[b] === to[here] - 1) next = b; }
      if (next === NONE) throw Error('No supplier towards the station.');
      const [term] = materialTerms(collider.kernel, 'exchange', stocks.get(here) ?? 0, stocks.get(next) ?? 0);
      if (term.left !== 0 || term.right !== 4 || term.amplitudeHalves !== 2 || term.changeThirds !== 0) throw Error('The booked exchange is not the neutral full swap.');
      stocks.set(here, term.left); stocks.set(next, term.right); here = next; count++; exchanges++;
    }
    bookings[i * m + j] = count;
  }
  return {bookings, exchanges};
}

// Two-way times of pairs against the chain range: least squares with an intercept, the relative misfit and
// its harmonics in the bearing of the chain chart of the same chain length.
function compare(prep, twoWay) {
  const {m, chains} = prep, out = {};
  for (const T of CHAINS) {
    const range = chains[T].range, view = (pairs, perReflector) => {
      const kept = pairs.filter(([i, j]) => Number.isFinite(twoWay(i, j)));
      if (kept.length < 6) return {pairs: pairs.length, reached: kept.length};
      const x = kept.map(([i, j]) => range[i * m + j]), y = kept.map(([i, j]) => twoWay(i, j)), line = fit(x, y), angles = kept.map(([i, j]) => bearing(prep, T, i, j));
      const h = harmonics(line.misfit.map((v, k) => [angles[k], v]), {relative: false});
      return {pairs: pairs.length, reached: kept.length, records_per_unit_of_chain_range: round(line.slope), intercept_in_records: round(line.intercept),
        mean_misfit: round(line.mean, 4), worst_misfit: round(line.worst, 4), harmonics_2_4_6_of_the_misfit: h.map(v => round(v.amplitude, 4)),
        from_random_bearings_95th_percentile: h.map(v => round(v.random_bearings_95th_percentile, 4)),
        misfit_per_reflector: perReflector ? line.misfit.map(v => round(v, 4)) : undefined};
    };
    out['chain_length_' + T] = {row_of_A: view(rowPairs(m), true), table_of_all_pairs: view(allPairs(m), false)};
  }
  return out;
}

// ------------------------------------------------------------------ the race on one preparation
function race(complete) {
  const prep = prepare(complete), {model, g, seams, stations, m, first, chains, charts} = prep, A = stations[0];
  const result = {every_gateway_enrolled: complete, owners: model.owners, enrolled_seams: seams.count, observer_A: A, stations,
    enrolled_gateways_of_each_station: stations.map(a => [0, 1, 2].filter(s => g.peers[3 * a + s] !== NONE).length)};
  const from = prep.distance[0]; let last = 0; for (let i = 0; i < model.owners; i++) if (from[i] > last) last = from[i];
  result.journals = {last_version_of_A: last, every_owner_of_its_component_has_at_least: Math.ceil(last / 2), window_of_a_launch_in_records: WINDOW};
  if (Math.ceil(last / 2) < WINDOW) throw Error('A journal is shorter than the window.');
  let nearRow = Infinity, farRow = 0, nearPair = Infinity, farPair = 0;
  for (const [i, j] of allPairs(m)) { const d = first[i * m + j]; nearPair = Math.min(nearPair, d); farPair = Math.max(farPair, d); if (!i) { nearRow = Math.min(nearRow, d); farRow = Math.max(farRow, d); } }
  result.stations_in_gateways = {reflectors_from_A: [nearRow, farRow], pairs_apart: [nearPair, farPair]};
  result.rulers = Object.fromEntries(CHAINS.map(T => ['chain_length_' + T, {flat_chart_misses_the_chain_range_by: round(chains[T].chart.misfit.mean, 4), least_direction: round(chains[T].chart.least, 4),
    journals_certified_through_version: chains[T].read.certifiedThrough, weight_crossing_the_rim: round(chains[T].read.lost, 3),
    sixth_harmonic_of_first_receipts_per_chart_distance_by_the_ruler_reader: (h => ({amplitude: round(h.amplitude, 4), random_bearings_95th_percentile: round(h.chance, 4)}))(bearingHarmonics(chains[T].chart.coordinates, first, m, {orders: [6]}).orders[0])}]));
  // Charts: diagnostics of the computation.
  result.face_charts = {};
  for (const chart of Object.values(charts)) {
    const mark = clusters(chart, seams), sorted = mark.sizes.slice().sort((a, b) => b - a), lambda = greatestCurl(chart, seams);
    let longest = 0, boundary = 0, above = 0; for (const l of chart.walkLengths) longest = Math.max(longest, l);
    for (let f = 0; f < chart.faces; f++) { const l = chart.start[f + 1] - chart.start[f]; boundary = Math.max(boundary, l); if (l > 36) above++; }
    const reading = (lower, upper) => upper < 4 ? 'stable' : lower > 4 ? 'unstable' : 'undecided by these bounds';
    result.face_charts[chart.name] = {faces: chart.faces, rings_of_the_screen: charts.ring.rings, faces_as_a_share_of_the_rings: chart.name === 'ring' ? round(chart.faces / charts.ring.rings, 4) : undefined,
      clusters_of_faces_that_share_a_seam: mark.sizes.length, largest_cluster: sorted[0], longest_walk_of_a_face_in_owners: longest,
      faces_whose_walk_repeats_an_owner: chart.facesWhoseWalkRepeatsAnOwner, seams_walked_twice_by_one_face: chart.seamsWalkedTwice,
      faces_with_no_boundary: chart.facesWithNoBoundary, longest_boundary_of_a_face_in_seams: boundary, faces_with_a_boundary_of_more_than_36_seams: above,
      curl_eigenvalue_reached_by_power_iteration_a_lower_bound: round(lambda, 5), upper_bound_twice_the_longest_boundary: 2 * boundary,
      stability_needs_step_squared_times_the_greatest_eigenvalue_below: 4,
      at_step_one_third: {lower_bound: round(lambda / 9, 4), upper_bound: round(2 * boundary / 9, 4), reading: reading(lambda / 9, 2 * boundary / 9)},
      at_step_one_sixth: {lower_bound: round(lambda / 36, 4), upper_bound: round(2 * boundary / 36, 4), reading: reading(lambda / 36, 2 * boundary / 36)},
      faces_through_A: facesThrough(chart, A).length};
  }
  // Channels J and M.
  const journal = journalRow(prep), tags = tagRuns(prep);
  const J = (i, j) => 2 * first[i * m + j], M1 = (i, j) => tags.bookings[i * m + j] + tags.bookings[j * m + i], M2 = (i, j) => 2 * M1(i, j);
  let journalAgrees = 0; journal.rows.forEach((row, k) => { if (row.reception === first[k + 1] && row.back === 2 * first[k + 1]) journalAgrees++; });
  result.channel_J = {reader: 'causalSet of the collider, all consultations, the history of A through version ' + journal.tip, records_in_that_history: journal.records,
    reflectors_reached: journal.rows.filter(row => row.back !== NONE).length, return_at_twice_the_first_receipt_range: journalAgrees + ' of ' + journal.rows.length, against_the_chain_range: compare(prep, J)};
  let tagTies = 0, tagTiesOfAllPairs = 0; for (const [i, j] of allPairs(m)) if (M1(i, j) === J(i, j)) { tagTiesOfAllPairs++; if (!i) tagTies++; }
  result.channel_M = {booked_exchanges_through_the_compiled_kernel: tags.exchanges, reflectors_reached: m - 1, one_exchange_per_appointment_equals_J: tagTies + ' of ' + (m - 1),
    one_exchange_per_appointment_equals_J_in_the_table_of_all_pairs: tagTiesOfAllPairs + ' of ' + m * (m - 1) / 2,
    note: 'On one exchange per appointment the two-way time is the number of booked exchanges, on alternate appointments twice that. Against the chain range M reads as J does, since a rescaling changes no relative misfit.'};
  // Channel F.
  const variants = complete
    ? [{key: 'ring_chart_step_one_third', chart: charts.ring, p: 3, stepsPerRecord: 1, main: true}, {key: 'ring_chart_two_steps_of_one_sixth', chart: charts.ring, p: 6, stepsPerRecord: 2}]
    : [{key: 'ring_chart_step_one_third', chart: charts.ring, p: 3, stepsPerRecord: 1}, {key: 'walk_chart_two_steps_of_one_sixth', chart: charts.walk, p: 6, stepsPerRecord: 2, main: true}];
  result.channel_F = {};
  let mainRun = null, mainVariant = null;
  for (const v of variants) {
    const run = fieldRuns(prep, v.chart, v), env = (i, j) => run.group[i * m + j] + run.group[j * m + i], ph = (i, j) => run.phase[i * m + j] + run.phase[j * m + i];
    const fr = (i, j) => run.frontAt[i * m + j] === NONE || run.frontAt[j * m + i] === NONE ? NaN : run.frontAt[i * m + j] + run.frontAt[j * m + i];
    const fl = FLOORS.map((_, k) => (i, j) => run.floorAt[k][i * m + j] === NONE || run.floorAt[k][j * m + i] === NONE ? NaN : run.floorAt[k][i * m + j] + run.floorAt[k][j * m + i]);
    let rowRead = 0, rowBoth = 0, rowPeak = 0, pairsBoth = 0, pairsPeak = 0, pairsFront = 0, edges = 0, lates = 0, least = Infinity, most = 0, frontLeast = Infinity, frontMost = 0;
    for (let j = 1; j < m; j++) { if (run.read[j]) rowRead++; if (run.read[j] && run.read[j * m]) rowBoth++; if (Number.isFinite(env(0, j))) rowPeak++;
      if (run.read[j]) { least = Math.min(least, run.raw[j]); most = Math.max(most, run.raw[j]); } if (run.frontAt[j] !== NONE) { frontLeast = Math.min(frontLeast, run.frontSize[j]); frontMost = Math.max(frontMost, run.frontSize[j]); } }
    for (const [i, j] of allPairs(m)) { if (run.read[i * m + j] && run.read[j * m + i]) pairsBoth++; if (Number.isFinite(env(i, j))) pairsPeak++; if (Number.isFinite(fr(i, j))) pairsFront++; if (run.edge[i * m + j] || run.edge[j * m + i]) edges++;
      if (run.read[i * m + j] && run.read[j * m + i] && (run.late[i * m + j] || run.late[j * m + i])) lates++; }
    result.channel_F[v.key] = {chart: v.chart.name, step: '1/' + v.p, face_steps_per_record: v.stepsPerRecord,
      stations_that_can_launch: Array.from(run.launched).reduce((a, b) => a + b, 0), faces_launched_by_A: run.facesLaunched[0],
      sizes_of_the_clusters_of_the_launch_faces_of_each_station: run.clusters.sizes.length > 1 ? stations.map(a => facesThrough(v.chart, a).map(f => run.clusters.sizes[run.clusters.label[f]])) : undefined,
      reflectors_that_read_the_launch_of_A: rowRead, reflectors_with_a_reading_both_ways: rowBoth, reflectors_with_a_resolved_peak_both_ways: rowPeak,
      pairs_with_a_reading_both_ways: pairsBoth + ' of ' + m * (m - 1) / 2, pairs_with_a_resolved_peak_both_ways: pairsPeak, pairs_with_a_first_nonzero_reading_both_ways: pairsFront, pairs_with_a_peak_at_the_edge_of_the_window: edges,
      pairs_with_a_reading_both_ways_whose_greatest_envelope_lies_in_the_last_quarter_of_the_window: lates,
      greatest_change_read_by_the_reflectors_of_A_in_units_of_e: rowRead ? [round(least / 3, 3), round(most / 3, 3)] : null,
      size_of_the_first_nonzero_reading_at_the_reflectors_of_A_in_units_of_e: Number.isFinite(frontLeast) ? [(frontLeast / 3).toExponential(2), (frontMost / 3).toExponential(2)] : null,
      greatest_reading_of_A_on_its_own_seams_at_records_40_80_120_160_in_thirds: [40, 80, 120, 160].map(n => round(run.own[n], 3)),
      envelope_peak_against_the_chain_range: compare(prep, env), phase_delay_against_the_chain_range: compare(prep, ph), first_nonzero_reading_against_the_chain_range: compare(prep, fr),
      first_reading_above_a_floor: Object.fromEntries(FLOORS.map(([a, b], k) => {
        const count = pairs => { let reached = 0, before = 0, tie = 0, after = 0; for (const [i, j] of pairs) { const t = fl[k](i, j); if (!Number.isFinite(t)) continue; reached++; if (t < 2 * prep.first[i * m + j]) before++; else if (t === 2 * prep.first[i * m + j]) tie++; else after++; } return {pairs: pairs.length, reached, returns_before_J: before, with_J: tie, after_J: after}; };
        return ['floor_' + a + '_in_' + b + '_of_e', {row_of_A: count(rowPairs(m)), table_of_all_pairs: count(allPairs(m))}]; }))};
    if (v.main) { mainRun = {run, env, ph, fr, fl}; mainVariant = v; }
    v.run = {run, env, ph, fr, fl};
  }
  const {run, env, ph, fr, fl} = mainRun, crest = values => { // against the layout of the screen: a diagnostic of the computation
    const layout = screenLayout(model, stations), rows = [];
    for (const [i, j] of allPairs(m)) if (Number.isFinite(values(i, j))) rows.push([Math.atan2(layout.coordinates[1][j] - layout.coordinates[1][i], layout.coordinates[0][j] - layout.coordinates[0][i]), values(i, j) / chains[200].range[i * m + j]]);
    return harmonics(rows, {orders: [2, 6]});
  };
  if (!complete) {
    // The step of one third on the walk chart, from A alone.
    const unstable = fieldRuns(prep, charts.walk, {p: 3, stepsPerRecord: 1, front: false, launchers: [0]});
    result.channel_F.walk_chart_step_one_third = {chart: 'walk', step: '1/3', face_steps_per_record: 1,
      greatest_reading_of_A_on_its_own_seams_at_records_0_40_80_120_160_in_thirds: [0, 40, 80, 120, 160].map(n => unstable.own[n].toExponential(3)),
      note: 'The readings of this run grow from record to record: on this chart the step of one third lies above the stability bound of the face step.'};
  } else {
    // Controls that test the reader: a planted anisotropy, and the six sides of J against the layout.
    const plant = plantWeights(g, seams, charts.ring, A, PLANT), planted = fieldRuns(prep, charts.ring, {p: 3, stepsPerRecord: 1, weight: plant.w, front: false});
    const plantedEnv = (i, j) => planted.group[i * m + j] + planted.group[j * m + i];
    const pair = screenLayout(model, [A, g.across[3 * A]]);
    const gateway = Math.atan2(pair.coordinates[1][1] - pair.coordinates[1][0], pair.coordinates[0][1] - pair.coordinates[0][0]) * 180 / Math.PI;
    const fold = (x, turn) => ((x % turn) + turn + turn / 2) % turn - turn / 2;
    const plantedCrest = crest(plantedEnv)[0], predicted = (1 / ((1 + 2 * PLANT.weight) / 2) - 1 / 1.5) / (1 / ((1 + 2 * PLANT.weight) / 2) + 1 / 1.5) / 2;
    const journalCrest = crest(J)[1], frontCrest = crest(fr)[1];
    result.controls = {
      planted_anisotropy: {seams_read_at_weight: PLANT.weight, seams_planted: plant.planted, rings_assigned: plant.ringsAssigned, conflicts_of_the_family_rule: plant.conflicts,
        second_harmonic_in_the_long_wave_limit: round(predicted, 4), envelope_peak_against_the_chain_range: compare(prep, plantedEnv),
        against_the_layout: {second_harmonic_of_two_way_time_per_chain_range: round(plantedCrest.amplitude, 4), crest_from_the_bearing_of_the_slot_0_gateway_of_A_in_degrees: round(fold(plantedCrest.crest_degrees - gateway, 180), 2)}},
      six_sides_of_J: {sixth_harmonic_of_counting_gateways_on_a_lattice_of_triangles: round(2 / 35, 4), against_the_layout: {sixth_harmonic_of_two_way_time_per_chain_range: round(journalCrest.amplitude, 4),
        crest_from_the_bearing_of_the_slot_0_gateway_of_A_in_degrees: round(fold(journalCrest.crest_degrees - gateway, 60), 2)}},
      six_sides_of_the_first_nonzero_reading_of_F: {against_the_layout: {sixth_harmonic_of_two_way_time_per_chain_range: round(frontCrest.amplitude, 4),
        crest_from_the_bearing_of_the_slot_0_gateway_of_A_in_degrees: round(fold(frontCrest.crest_degrees - gateway, 60), 2)}}};
    // Where the misfit of F lies, against the layout: a cell and the cell across a gateway point opposite
    // ways. The orientation of a cell is the parity of the middle-child digits of its address. The three seams
    // of an owner lie off its centre, which gives the reading a third harmonic with the sign of the two
    // orientations.
    const orientation = stations.map(a => { let n = 0; for (let key = a, k = 0; k < LEVEL; k++, key = Math.floor(key / 4)) if (key % 4 === 3) n++; return n % 2 ? -1 : 1; });
    const pairs = allPairs(m), x = pairs.map(([i, j]) => chains[200].range[i * m + j]), study = values => {
      const y = pairs.map(([i, j]) => values(i, j)), line = fit(x, y), residual = y.map((v, k) => v - line.intercept - line.slope * x[k]);
      let cc = 0, cs = 0, ss = 0, rc = 0, rs = 0;
      pairs.forEach(([i, j], k) => { const sign = (orientation[i] - orientation[j]) / 2, t = 3 * bearing(prep, 200, i, j), c = sign * Math.cos(t), sn = sign * Math.sin(t); cc += c * c; cs += c * sn; ss += sn * sn; rc += c * residual[k]; rs += sn * residual[k]; });
      const det = cc * ss - cs * cs, a = (rc * ss - rs * cs) / det, b = (rs * cc - rc * cs) / det;
      const sd = list => Math.sqrt(list.reduce((sum, v) => sum + v * v, 0) / list.length);
      const equal = residual.filter((_, k) => orientation[pairs[k][0]] === orientation[pairs[k][1]]), opposite = residual.filter((_, k) => orientation[pairs[k][0]] !== orientation[pairs[k][1]]);
      return {misfit_in_records_root_mean_square: round(sd(residual), 4), third_harmonic_with_the_sign_of_the_orientations_in_records: round(Math.hypot(a, b), 4),
        pairs_of_equal_orientation: equal.length, misfit_of_the_pairs_of_equal_orientation_in_records: round(sd(equal), 4),
        pairs_of_opposite_orientation: opposite.length, misfit_of_the_pairs_of_opposite_orientation_in_records: round(sd(opposite), 4)};
    };
    result.where_the_misfit_of_F_lies_against_the_layout = {envelope_peak: study(env), phase_delay: study(ph)};
    // The same field time per record in two steps.
    const a = variants[0].run, b = variants[1].run; let worst = 0, mean = 0, count = 0;
    for (const [i, j] of pairs) { const d = Math.abs(b.env(i, j) / a.env(i, j) - 1); worst = Math.max(worst, d); mean += b.env(i, j) / a.env(i, j) - 1; count++; }
    result.two_steps_of_one_sixth_against_one_step_of_one_third = {pairs: count, mean_relative_difference_of_the_two_way_time: round(mean / count, 4), greatest: round(worst, 4)};
    // Identities of the update and of the declared calendar. They test the reader's subtraction of the launch
    // and the ratio of F to J, and are no controls that can fail.
    const off = fieldRuns(prep, charts.ring, {p: 3, stepsPerRecord: 1, curl: false, launchers: [0]});
    let reading = 0, between = 0; for (let j = 1; j < m; j++) { if (off.read[j]) reading++; if (M1(0, j) < env(0, j) && env(0, j) < M2(0, j)) between++; }
    result.identities = {curl_off: {reflectors_that_read_the_launch_of_A: reading, with_the_curl_on: result.channel_F.ring_chart_step_one_third.reflectors_that_read_the_launch_of_A,
        note: 'With no face kick no face value changes, so no seam changes.'},
      alternate_appointments: {reflectors_of_A_with_M1_before_F_at_the_peak_before_M2: between + ' of ' + (m - 1), note: 'M1 equals J by route and calendar and M2 is twice M1 by declaration, so F lies between them exactly when its time is between one and two times that of J.'}};
  }
  // The row of A, reading by reading, on the hands. For J the journal fixes every count: a version counts an
  // owner's records from its own home record. For M and F the declared calendar pairs a face step with one
  // record of every owner, and no record fixes which: the zeros of the hands against the steps are drawn twice.
  const offsets = [offsetsOf(stations, 0), offsetsOf(stations, 1)], none = stations.map(() => 0), rows = [], T0 = CHAINS[CHAINS.length - 1];
  let handWorst = 0, oneWayShift = 0;
  const orderOf = (i, j) => {
    const times = {F_first_nonzero: fr(i, j), J: J(i, j), M1: M1(i, j), F_peak: env(i, j), M2: M2(i, j)}, names = Object.keys(times).filter(k => Number.isFinite(times[k])).sort((p, q) => times[p] - times[q]);
    return names.map((k, n) => (n ? (Math.abs(times[k] - times[names[n - 1]]) < 1e-9 ? ' = ' : ' < ') : '') + k).join('');
  };
  for (let j = 1; j < m; j++) {
    const events = (out, back, turnaround, zeros = offsets) => zeros.map(off => {
      const launch = off[0], reception = off[j] + out, reemission = Math.ceil(reception - 1e-9) + turnaround, calendar = reemission - off[j], home = off[0] + calendar + back;
      return {reception, reemission, home, two_way: home - launch - (reemission - reception), one_way_across_two_hands: reception - launch};
    });
    const channels = {J: events(first[j], first[j], TURNAROUND.J, [none, none]), M1: events(tags.bookings[j], tags.bookings[j * m], TURNAROUND.M), M2: events(2 * tags.bookings[j], 2 * tags.bookings[j * m], TURNAROUND.M)};
    if (Number.isFinite(env(0, j))) channels.F = events(run.group[j], run.group[j * m], TURNAROUND.F);
    const line = [stations[j], first[j], ...CHAINS.map(T => round(chains[T].range[j], 5)), round(bearing(prep, T0, 0, j) * 180 / Math.PI, 2)];
    for (const name of ['J', 'M1', 'M2', 'F']) {
      if (!channels[name]) { line.push(null, null, null, null); continue; }
      const [e0, e1] = channels[name];
      handWorst = Math.max(handWorst, Math.abs(e0.two_way - e1.two_way)); oneWayShift = Math.max(oneWayShift, Math.abs(e0.one_way_across_two_hands - e1.one_way_across_two_hands));
      line.push(round(e0.reception, 8), e0.reemission, round(e0.home, 8), round(e0.two_way, 6));
    }
    line.push(round(ph(0, j), 5), Number.isFinite(fr(0, j)) ? fr(0, j) : null, ...FLOORS.map((_, k) => Number.isFinite(fl[k](0, j)) ? fl[k](0, j) : null),
      run.read[j] ? round(run.raw[j] / 3, 4) : null, Number.isFinite(run.frontSize[j]) ? (run.frontSize[j] / 3).toExponential(2) : null, orderOf(0, j));
    rows.push(line);
  }
  const perChannel = name => ['reception on the reflector\'s hand', 're-emission on the reflector\'s hand', 'return on A\'s hand', 'two-way time'].map(text => name + ': ' + text);
  result.row_of_A = {field_variant: mainVariant.key, launch_on_the_hand_of_A: 0, zeros: 'A counts from its launch. Each reflector counts from a zero of its own, drawn for M and F and its home record for J.',
    columns: ['reflector', 'first-receipt range', ...CHAINS.map(T => 'chain range at T = ' + T), 'bearing in the chain chart at T = ' + T0 + ' in degrees', ...['J', 'M1', 'M2', 'F at the envelope peak'].flatMap(perChannel),
      'F by phase delay: two-way time', 'F first nonzero reading: two-way time', ...FLOORS.map(([a, b]) => 'F first reading above ' + a + '/' + b + ' e: two-way time'), 'greatest change read, in units of e', 'size of the first nonzero reading, in units of e', 'order of the returns'],
    rows};
  // The table that the reader compiles: every pair, each station in turn as the launching observer.
  const table = [], orders = new Map(), allOrders = new Map();
  for (const line of rows) orders.set(line[line.length - 1], (orders.get(line[line.length - 1]) ?? 0) + 1);
  for (const [i, j] of allPairs(m)) {
    table.push([i, j, first[i * m + j], round(chains[CHAINS[0]].range[i * m + j], 6), round(chains[T0].range[i * m + j], 6), round(bearing(prep, T0, i, j) * 180 / Math.PI, 3),
      J(i, j), M1(i, j), round(env(i, j), 5), round(ph(i, j), 5), Number.isFinite(fr(i, j)) ? fr(i, j) : null, round(run.group[i * m + j], 5), round(run.group[j * m + i], 5)]);
    const text = orderOf(i, j); allOrders.set(text, (allOrders.get(text) ?? 0) + 1);
  }
  result.table_of_all_pairs = {field_variant: mainVariant.key, columns: ['station i', 'station j', 'first-receipt range', 'chain range at T = ' + CHAINS[0], 'chain range at T = ' + T0, 'bearing in the chain chart at T = ' + T0 + ' in degrees',
    'two-way J', 'two-way M1', 'two-way F at the envelope peak', 'two-way F by phase delay', 'two-way F first nonzero', 'one-way F from i to j', 'one-way F from j to i'], rows: table};
  const ratio = (num, den) => { let lo = Infinity, hi = 0, n = 0, rowLo = Infinity, rowHi = 0; for (const [i, j] of allPairs(m)) { const r = num(i, j) / den(i, j); if (Number.isFinite(r)) { lo = Math.min(lo, r); hi = Math.max(hi, r); n++; if (!i) { rowLo = Math.min(rowLo, r); rowHi = Math.max(rowHi, r); } } }
    return {pairs: n, least: round(lo, 4), greatest: round(hi, 4), least_in_the_row_of_A: round(rowLo, 4), greatest_in_the_row_of_A: round(rowHi, 4)}; };
  result.order_of_the_channels = {field_variant: mainVariant.key, on_the_declared_calendar_in_the_row_of_A: Object.fromEntries(orders), in_the_table_of_all_pairs: Object.fromEntries(allOrders),
    two_way_time_of_F_at_the_envelope_peak_per_two_way_time_of_J: ratio(env, J), two_way_time_of_the_first_nonzero_reading_of_F_per_two_way_time_of_J: ratio(fr, J),
    two_way_time_of_the_first_reading_above_a_floor_per_two_way_time_of_J: Object.fromEntries(FLOORS.map(([a, b], k) => ['floor_' + a + '_in_' + b + '_of_e', ratio(fl[k], J)])),
    note: 'With q face steps per committed record in place of one and the carrier kept, F at the envelope peak returns before J in every pair when q exceeds the greatest ratio and after J in every pair when q is below the least.'};
  // The hands. The two-way time does not depend on the zeros of the hands, an identity of the protocol. Equal
  // hand rates are a declaration of the calendar: the size of a rate difference is given for the turnaround of F.
  let least = Infinity, most = 0; for (const [i, j] of allPairs(m)) if (Number.isFinite(env(i, j))) { least = Math.min(least, env(i, j)); most = Math.max(most, env(i, j)); }
  const shift = RATE_DIFFERENCE * TURNAROUND.F;
  result.hands = {greatest_change_of_a_two_way_time_between_two_draws_of_the_zeros_of_the_hands: handWorst, greatest_change_of_a_one_way_difference_across_two_hands: oneWayShift,
    equal_rates: !complete ? undefined : {declared: 'Every hand advances one record per face step of the calendar.', a_rate_difference_of: RATE_DIFFERENCE, turnaround_of_F_in_records: TURNAROUND.F, moves_a_two_way_time_of_F_by_records: round(shift, 4),
      two_way_times_of_F_at_the_envelope_peak_in_records: [round(least, 5), round(most, 5)], as_a_share_of_those_times: [round(shift / most, 3), round(shift / least, 3)]}};
  return {seed: model.seed, result};
}

const output = {schema: 'reciprocal_seam.signal_race.race.v1', experiment: 'E21-A of the row 21 solution: a race of identified signals on one clock', release: RELEASE, run_manifest_sha256: MANIFEST_SHA256, seed: null,
  inputs_sha256: collider.digests,
  declarations: {level: LEVEL, stations: {reach: REACH, count: COUNT, apart: APART, draw: DRAW}, chain_lengths: CHAINS, window_in_records: WINDOW, carrier_period_in_records: CARRIER_PERIOD, gaussian_window_in_records: SIGMA,
    draws_of_random_bearings: DRAWS, turnaround_in_records: TURNAROUND, detector_floors_in_units_of_e: FLOORS.map(([a, b]) => a + '/' + b),
    face_charts: {ring: 'every ring of five or six owners whose seams are all enrolled is one oriented face', walk: 'every face of the enrolled graph as it lies on the sphere, with its whole boundary walk; a seam walked both ways drops out'},
    calendar: 'one face step of 1/3 per committed record of every owner; on the walk chart of the registered enrollment two face steps of 1/6', hand: 'port-zero two-mode hand, one pi/6 exposure per own committed record; a reading is the count of own records',
    hand_phase_per_record_in_radians: round(HAND_PHASE_PER_RECORD, 12), launch: 'one unit of e booked once around each face that passes the launching owner', planted_anisotropy: PLANT, tag: 'upper weak (label 4) over vacancy (label 0), booked full exchange',
    predictions_written_with_the_test: {sixth_harmonic_of_J: round(2 / 35, 4), harmonics_of_F_at_the_envelope_peak: 'none above the level of random bearings', order_of_the_returns: 'F first nonzero < J = M1 < F at the envelope peak < M2',
      two_way_time_of_F_at_the_envelope_peak_per_two_way_time_of_J: [1.06, 1.22]}},
  preparations: {}};
for (const complete of [true, false]) {
  const {seed, result} = race(complete);
  output.preparations[complete ? 'every_gateway_enrolled' : 'registered_enrollment'] = result;
  output.seed = String(seed);
}
writeFileSync(fileURLToPath(new URL('race.json', import.meta.url)), compact(output) + '\n');

// ------------------------------------------------------------------ summary
const show = (name, c) => {
  for (const T of CHAINS) for (const [where, v] of Object.entries(c['chain_length_' + T])) {
    if (v.mean_misfit === undefined) { console.log('   ', name, 'T', T, where, 'reached', v.reached, 'of', v.pairs); continue; }
    console.log('   ', name.padEnd(18), 'T', T, where.padEnd(18), 'reached', String(v.reached).padStart(3), 'slope', String(v.records_per_unit_of_chain_range).padEnd(8), 'intercept', String(v.intercept_in_records).padEnd(9),
      'misfit', v.mean_misfit, 'harmonics 2/4/6', v.harmonics_2_4_6_of_the_misfit.map((x, k) => x + ' [' + v.from_random_bearings_95th_percentile[k] + ']').join(' '));
  }
};
for (const [name, r] of Object.entries(output.preparations)) {
  console.log('\n' + name, '| A', r.observer_A, '| seams', r.enrolled_seams);
  for (const [chart, d] of Object.entries(r.face_charts)) console.log('  chart', chart, '| faces', d.faces, '| clusters', d.clusters_of_faces_that_share_a_seam, '| largest', d.largest_cluster, '| curl eigenvalue', d.curl_eigenvalue_reached_by_power_iteration_a_lower_bound, '| step 1/3', d.at_step_one_third.reading);
  console.log('  J', r.channel_J.return_at_twice_the_first_receipt_range, 'return at twice the first-receipt range'); show('J', r.channel_J.against_the_chain_range);
  console.log('  M', r.channel_M.one_exchange_per_appointment_equals_J, 'equal to J');
  for (const [key, f] of Object.entries(r.channel_F)) {
    if (!f.envelope_peak_against_the_chain_range) { console.log('  F', key, JSON.stringify(f.greatest_reading_of_A_on_its_own_seams_at_records_0_40_80_120_160_in_thirds)); continue; }
    console.log('  F', key, '| reflectors that read A', f.reflectors_that_read_the_launch_of_A, '| with a peak both ways', f.reflectors_with_a_resolved_peak_both_ways, '| pairs', f.pairs_with_a_reading_both_ways, '| pairs with a peak', f.pairs_with_a_resolved_peak_both_ways);
    show('F envelope peak', f.envelope_peak_against_the_chain_range); show('F phase delay', f.phase_delay_against_the_chain_range); show('F first nonzero', f.first_nonzero_reading_against_the_chain_range);
  }
  console.log('  order in the row of A', JSON.stringify(r.order_of_the_channels.on_the_declared_calendar_in_the_row_of_A));
  if (r.controls) show('F planted', r.controls.planted_anisotropy.envelope_peak_against_the_chain_range);
}
