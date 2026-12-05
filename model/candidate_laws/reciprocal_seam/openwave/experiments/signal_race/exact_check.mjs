// Small cases that tie the pieces of race.mjs to the registered code.
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/exact_check.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
//   1. the ring chart (rings whose seams are all enrolled) is the set of all simple cycles of five or six
//      enrolled seams, by an exhaustive search of the gateway graph (Levels 4, 5 and 6);
//   2. the face step in whole numbers (first nonzero readings) equals ElectricField.step of the collider
//      (BigInt rationals) as an identity on every seam and face at every step, and the face step on typed
//      arrays (narrowband readings) equals it to rounding, on Level 4, with every gateway enrolled and with
//      the registered enrollment, on the ring chart and on the walk chart, at steps 1/3 and 1/6. A face of
//      the walk chart may pass an owner twice. The constructor of ElectricField refuses such a face, and the
//      faces of a chart that holds one are entered past the constructor;
//   3. the launch of race.mjs (three thirds around each face that passes the launch owner) is what booked
//      exchanges of one charged stock around those faces leave on the seams (compiled kernel through
//      ElectricField.compare), and the booked exchange of the neutral tag of channel M moves it with
//      amplitude one and no change of a seam;
//   4. the journal order of the engine (causalSet, all consultations) gives the reception and the return of
//      channel J that the ruler reader's first-receipt range gives (Level 4, every station of the draw).
// Writes exact-check.json beside this file.
import {writeFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
import {loadCollider, gateways, seamTable, ringChart, walkChart, FloatField, IntegerField, facesThrough, compact, NONE, RELEASE, MANIFEST_SHA256} from './lib.mjs';

const collider = await loadCollider(process.argv[2]);
const {rulerSphere, chooseStations, firstReceiptRanges} = collider.rulers;
const {ElectricField, rational, materialTerms} = collider.electric;
const {wiringFromPorts, causalSet} = collider.causal;
const out = {schema: 'reciprocal_seam.signal_race.exact_check.v1', release: RELEASE, seed: String(rulerSphere({level: 4}).seed), run_manifest_sha256: MANIFEST_SHA256, inputs_sha256: collider.digests, checks: {}};
const assert = (condition, message) => { if (!condition) throw Error('FAILED: ' + message); };

// ---------------------------------------------------------------- 1. the ring chart is the cycle rule
function simpleCycles(g, longest = 6) {
  // Every simple closed route of 3 to `longest` enrolled gateways, once, as its owner list.
  const {owners: n, peers} = g, found = new Set();
  const walk = (origin, path) => {
    const here = path[path.length - 1];
    for (let s = 0; s < 3; s++) {
      const next = peers[3 * here + s];
      if (next === NONE) continue;
      if (next === origin && path.length >= 3) { if (path[1] < path[path.length - 1]) found.add(path.join(',')); continue; }
      if (next > origin && !path.includes(next) && path.length < longest) { path.push(next); walk(origin, path); path.pop(); }
    }
  };
  for (let origin = 0; origin < n; origin++) walk(origin, [origin]);
  return found;
}
const canonical = owners => { // lowest owner first, towards its lower neighbour
  const k = owners.indexOf(Math.min(...owners)), turned = owners.slice(k).concat(owners.slice(0, k));
  return (turned[1] < turned[turned.length - 1] ? turned : [turned[0], ...turned.slice(1).reverse()]).join(',');
};
out.checks.ring_chart_is_every_simple_cycle_of_five_or_six_enrolled_seams = [];
for (const level of [4, 5, 6]) for (const complete of [true, false]) {
  const model = rulerSphere({level, complete}), g = gateways(collider, model), seams = seamTable(g), chart = ringChart(g, seams);
  const cycles = simpleCycles(g), rings = new Set(chart.walks.map(walk => canonical(walk.map(d => Math.floor(d / 3)))));
  const byLength = {}; for (const c of cycles) { const l = c.split(',').length; byLength[l] = (byLength[l] ?? 0) + 1; }
  assert(cycles.size === rings.size && [...cycles].every(c => rings.has(c)), 'cycle rule at level ' + level);
  out.checks.ring_chart_is_every_simple_cycle_of_five_or_six_enrolled_seams.push({level, every_gateway_enrolled: complete, enrolled_seams: seams.count,
    rings_of_the_screen: chart.rings, faces_of_the_ring_chart: chart.faces, simple_cycles_of_at_most_six_seams_by_length: byLength, equal: true});
}

// ---------------------------------------------------------------- 2. typed arrays and whole numbers against ElectricField.step
const number = q => { // a BigInt rational as a double
  if (q.n === 0n) return 0;
  const shift = BigInt(Math.max(0, q.d.toString(2).length - 1000, q.n.toString(2).length - 1000));
  return Number(q.n >> shift) / Number(q.d >> shift);
};
function exactField(g, seams, chart) {
  const edges = [];
  for (let id = 0; id < seams.count; id++) edges.push([seams.ends[2 * id], seams.ends[2 * id + 1]]);
  const simple = chart.walks.every(walk => new Set(walk.map(d => Math.floor(d / 3))).size === walk.length);
  const field = new ElectricField(edges, simple ? chart.walks.map(walk => walk.map(d => Math.floor(d / 3))) : []), keys = [];
  chart.walks.forEach((walk, f) => {
    const nodes = walk.map(d => Math.floor(d / 3));
    if (simple) { keys.push(nodes.join(',')); return; }
    // A face of the walk chart may pass an owner twice, which the constructor refuses. The walk is entered
    // as it is: ElectricField.step then adds a seam that is walked both ways with both signs.
    const key = 'walk' + f; keys.push(key);
    field.faces.set(key, {edges: nodes.map((a, i) => { const b = nodes[(i + 1) % nodes.length]; return a < b ? [a + '_' + b, 1n] : [b + '_' + a, -1n]; }), magnetic: rational(0)});
  });
  return {field, keys, throughTheConstructor: simple};
}
// Three thirds along the walk of face f, written seam by seam into the exact field.
function writeLoop(g, field, chart, f) {
  const sum = new Map();
  for (const dart of chart.walks[f]) { const a = Math.floor(dart / 3), b = g.peers[dart], key = Math.min(a, b) + '_' + Math.max(a, b); sum.set(key, (sum.get(key) ?? 0) + (a < b ? 1 : -1)); }
  for (const [key, value] of sum) if (value) { const [a, b] = key.split('_').map(Number), before = field.read(a, b); field.write(a, b, rational(before.n + BigInt(3 * value) * before.d, before.d)); }
}
out.checks.typed_arrays_and_whole_numbers_equal_ElectricField_step = [];
let compared = 0;
for (const complete of [true, false]) for (const p of [3, 6]) {
  const level = 4, steps = 30, model = rulerSphere({level, complete}), g = gateways(collider, model), seams = seamTable(g);
  for (const chart of [ringChart(g, seams), walkChart(g, seams)]) {
    // Launches: the faces that pass the centre, as in race.mjs, and the face with the longest walk alone.
    let big = 0; chart.walkLengths.forEach((l, f) => { if (l > chart.walkLengths[big]) big = f; });
    for (const [name, launch] of [['the faces that pass the centre', facesThrough(chart, model.centre)], ['the face with the longest walk', [big]]]) {
      const float = new FloatField(seams, chart, {h: 1 / p}), whole = new IntegerField(seams, chart, {p}), {field, keys, throughTheConstructor} = exactField(g, seams, chart);
      for (const f of launch) { float.launch(f); whole.launch(f); writeLoop(g, field, chart, f); }
      let worst = 0, greatest = 0, nonzero = 0, readings = 0, exactZeroInsideFloat = 0;
      for (let step = 0; step <= steps; step++) {
        if (step) { float.step(); whole.step(); field.step(rational(1, p)); }
        const scale = BigInt(p * p) ** BigInt(step);
        for (let id = 0; id < seams.count; id++) {
          const exact = field.read(seams.ends[2 * id], seams.ends[2 * id + 1]), x = number(exact), y = float.E[id];
          // Whole numbers: e_n / p^(2n) is the exact reading, as an identity of BigInt.
          assert((whole.e.get(id) ?? 0n) * exact.d === exact.n * scale, 'whole-number step at seam ' + id + ', step ' + step);
          assert(whole.nonzero(id) === (exact.n !== 0n), 'nonzero reading at seam ' + id);
          if (exact.n === 0n && y !== 0) exactZeroInsideFloat++;
          if (exact.n !== 0n) nonzero++;
          greatest = Math.max(greatest, Math.abs(x)); worst = Math.max(worst, Math.abs(x - y) / Math.max(1, greatest)); readings++;
        }
        chart.walks.forEach((_, k) => {
          const exact = field.faces.get(keys[k]).magnetic, x = number(exact);
          if (step) assert((whole.b.get(k) ?? 0n) * exact.d === exact.n * BigInt(p) ** BigInt(2 * step - 1), 'whole-number face value');
          worst = Math.max(worst, Math.abs(x - float.B[k]) / Math.max(1, greatest));
        });
      }
      assert(worst < 1e-12, 'float differs from exact by ' + worst);
      compared += readings;
      out.checks.typed_arrays_and_whole_numbers_equal_ElectricField_step.push({level, every_gateway_enrolled: complete, chart: chart.name, faces: chart.faces,
        faces_whose_walk_repeats_an_owner: chart.facesWhoseWalkRepeatsAnOwner, faces_entered_through_the_constructor_of_ElectricField: throughTheConstructor, step: '1/' + p, launch: name,
        faces_launched: launch.length, steps, seam_readings_compared: readings, exact_nonzero_seam_readings: nonzero, greatest_exact_reading_in_thirds: greatest,
        whole_number_step_equal_to_the_exact_step_on_every_seam_and_face: true, greatest_difference_of_the_typed_arrays_relative_to_the_greatest_reading: worst,
        readings_that_are_exactly_zero_and_nonzero_on_the_typed_arrays: exactZeroInsideFloat});
    }
  }
}
out.checks.typed_arrays_and_whole_numbers_summary = (rows => ({runs: rows.length, seam_readings_compared: compared,
  greatest_difference_of_the_typed_arrays_relative_to_the_greatest_reading: Math.max(...rows.map(r => r.greatest_difference_of_the_typed_arrays_relative_to_the_greatest_reading)),
  most_readings_of_one_run_that_are_exactly_zero_and_nonzero_on_the_typed_arrays: Math.max(...rows.map(r => r.readings_that_are_exactly_zero_and_nonzero_on_the_typed_arrays)),
  runs_with_faces_entered_past_the_constructor_of_ElectricField: rows.filter(r => !r.faces_entered_through_the_constructor_of_ElectricField).length}))(out.checks.typed_arrays_and_whole_numbers_equal_ElectricField_step);

// ---------------------------------------------------------------- 3. the launch and the tag through the kernel
{
  const level = 4, model = rulerSphere({level, complete: true}), g = gateways(collider, model), seams = seamTable(g), chart = ringChart(g, seams);
  const launch = facesThrough(chart, model.centre), {field} = exactField(g, seams, chart), stocks = new Map();
  for (let i = 0; i < model.owners; i++) stocks.set(BigInt(i), 4);      // upper weak, charge 0
  stocks.set(BigInt(model.centre), 5);                                     // lower weak, charge -3 thirds
  let bookings = 0;
  for (const f of launch) {
    const ring = chart.walks[f].map(d => Math.floor(d / 3)), k = ring.indexOf(model.centre), route = ring.slice(k).concat(ring.slice(0, k));
    for (let i = 0; i < route.length; i++) {
      const a = route[i], b = route[(i + 1) % route.length], record = field.compare(collider.kernel, 'exchange', stocks, a, b, 0);
      assert(record.term.amplitudeHalves === 2 && record.before[0] === 5 && record.term.right === 5 && record.term.changeThirds === 3, 'booked exchange of the charged stock');
      bookings++;
    }
    assert(stocks.get(BigInt(model.centre)) === 5 && [...stocks.values()].filter(v => v === 5).length === 1, 'the charge is back at the launch owner');
  }
  const float = new FloatField(seams, chart); for (const f of launch) float.launch(f);
  let differing = 0, loaded = 0, own = 0;
  for (let id = 0; id < seams.count; id++) { const x = number(field.read(seams.ends[2 * id], seams.ends[2 * id + 1])); if (x !== float.E[id]) differing++; if (x !== 0) loaded++; }
  for (let s = 0; s < 3; s++) if (float.E[seams.seamOf[3 * model.centre + s]] !== 0) own++;
  assert(differing === 0 && loaded === 12 && own === 0, 'booked loops equal the launch');
  const tag = materialTerms(collider.kernel, 'exchange', 4, 0), back = materialTerms(collider.kernel, 'exchange', 0, 4);
  assert(tag.length === 1 && tag[0].left === 0 && tag[0].right === 4 && tag[0].amplitudeHalves === 2 && tag[0].changeThirds === 0, 'neutral tag exchange');
  assert(back.length === 1 && back[0].left === 4 && back[0].right === 0 && back[0].amplitudeHalves === 2 && back[0].changeThirds === 0, 'neutral tag exchange back');
  out.checks.launch_and_tag_through_the_compiled_kernel = {level, launch_owner: model.centre, rings_through_it: launch.length, booked_exchanges: bookings,
    charged_stock: 'lower weak (label 5, -3 thirds) over upper weak (label 4)', seams_loaded: loaded, loaded_seams_of_the_launch_owner: own,
    seams_differing_from_the_launch_of_race_mjs: differing, reading_on_each_loaded_seam_in_thirds: 3,
    neutral_tag: {stocks: 'upper weak (label 4) over vacancy (label 0)', terms: 1, amplitude_halves: 2, change_of_the_seam_in_thirds: 0}};
}

// ---------------------------------------------------------------- 4. channel J in the engine's journal order
out.checks.journal_reception_and_return = [];
for (const complete of [true, false]) {
  const level = 4, model = rulerSphere({level, complete}), stations = chooseStations(model, {reach: 10, count: 8, apart: 3}), first = firstReceiptRanges(model, stations), m = stations.length;
  const ports = Array.from({length: model.owners}, (_, i) => [0, 1, 2].filter(s => model.peers[3 * i + s] !== NONE).map(s => [s, model.peers[3 * i + s]]));
  const wiring = wiringFromPorts({ports});
  let pairs = 0;
  stations.forEach((a, i) => {
    let far = 0; for (let j = 0; j < m; j++) far = Math.max(far, first[i * m + j]);
    const set = causalSet(wiring, a, {tip: 2 * far, rule: 'consultations'});
    stations.forEach((b, j) => {
      if (i === j) return;
      let reception = NONE;
      for (let u = 0; u <= 2 * far && reception === NONE; u++) { const x = set.id(b, u); if (x !== NONE && set.since[x]) reception = u; }
      const back = set.firstTip[set.id(b, reception)];
      assert(reception === first[i * m + j] && back === 2 * first[i * m + j], 'journal reception and return');
      pairs++;
    });
  });
  out.checks.journal_reception_and_return.push({level, every_gateway_enrolled: complete, stations: m, ordered_pairs: pairs,
    reception_at_the_first_receipt_range_and_return_at_twice_it: true});
}

writeFileSync(fileURLToPath(new URL('exact-check.json', import.meta.url)), compact(out) + '\n');
const {typed_arrays_and_whole_numbers_equal_ElectricField_step: runs, ...rest} = out.checks;
console.log(compact(rest));
