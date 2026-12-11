// Compare the source-born lower at equal readings of its neutral partner clock.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync, writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {colliderRevision} from "../collider-revision.mjs";

const [flag, checkout, mode] = process.argv.slice(2);
assert.ok(flag === "--collider" && checkout && ["--verify", "--write"].includes(mode),
  "node flight.mjs --collider PATH --verify|--write");
const revision = colliderRevision(checkout);
const local = name => new URL(name, import.meta.url);
const normalized = name => readFileSync(name, "utf8").replaceAll("\r\n", "\n");
const hash = data => createHash("sha256").update(data).digest("hex");
const sourceText = normalized(local("../free_scale/words.json"));
const source = JSON.parse(sourceText);
const manifestText = normalized(local("../../../../runs/level202-r7904/manifest.json"));
const wiringText = normalized(local("../../../row_30/collective-wiring.json"));
assert.equal(hash(sourceText), "90b8d9bbff8dae99c60afd1bddc31b5eb91e4126d5193d27a011cf6ed4e61ea4");
assert.equal(hash(manifestText), source.manifest_sha256);
assert.equal(JSON.parse(manifestText).run, source.run);
assert.equal(hash(wiringText), source.wiring_sha256);
const chart = JSON.parse(wiringText);
const root = resolve(checkout, "docs/LSS");
const binary = readFileSync(resolve(root, "engine/lss.wasm"));
const reader = resolve(root, "electric-field.js");
assert.equal(hash(binary), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(hash(normalized(reader)), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField, rational, showFraction} = await import(pathToFileURL(reader).href);
const {edges, sites, path} = source;
const [a, b] = source.source_owners;
const home = chart.faces[1][0];
const clockPeer = chart.faces[0][3];
assert.deepEqual([a, b, source.replica_birth_rank_address], [chart.source.a, chart.source.b, chart.source.rank]);
assert.equal(path.indexOf(home), 2);
assert.ok(!path.includes(a) && !path.includes(clockPeer));

function restored(word) {
  const field = edges.map(([x, y], i) => [x, y, rational(...word.field[i].split("/").map(BigInt))]);
  return {stocks: new Map(sites.map((x, i) => [BigInt(x), word.stocks[i]])),
    field: new ElectricField(edges, chart.faces, field)};
}

function word(state) {
  return {stocks: sites.map(x => state.stocks.get(BigInt(x))),
    field: edges.map(([x, y]) => showFraction(state.field.read(x, y)))};
}

function book(state, op, x, y, branch = 0) {
  const result = state.field.compare(kernel, op, state.stocks, x, y, branch);
  assert.deepEqual(result.peer, rational(-result.outward.n, result.outward.d));
  if (op !== "repair") assert.equal(result.term.amplitudeHalves, 2);
  return result;
}

function launch(branch) {
  const state = restored(source.initial);
  const birth = book(state, "repair", a, b, branch);
  const r = source.branches[branch].write;
  assert.deepEqual([birth.term.coin, birth.term.collar, birth.term.amplitudeHalves, birth.term.left, birth.term.right],
    [r.coin, r.collar, r.amplitude_halves, ...r.after]);
  if (birth.term.left === 5) book(state, "exchange", a, b);
  book(state, "exchange", b, home);
  const prepared = word(state);
  assert.deepEqual(prepared, source.balanced.words[2]);
  return prepared;
}

function clock(state) {
  const labels = [a, clockPeer].map(x => state.stocks.get(BigInt(x)));
  assert.ok(labels.every(x => x === 0 || x === 4) && labels.includes(0) && labels.includes(4));
  for (const x of [a, clockPeer]) assert.deepEqual(state.field.enclosed([x]), rational(0));
  return Number(labels[0] === 4);
}

function detector(state) {
  // Each receiver compares its own outward electric cut and native single/vacancy reading.
  const reads = path.map(x => {
    const stock = state.stocks.get(BigInt(x));
    assert.ok(stock === 0 || stock === 5);
    const cut = state.field.boundary([x]);
    for (const [from, to, flux] of cut)
      assert.deepEqual(state.field.read(to, from), rational(-flux.n, flux.d));
    const charge = state.field.enclosed([x]);
    assert.deepEqual(charge, rational(kernel.electric_charge_thirds(stock)));
    return [Number(stock === 5), Number(charge.n)];
  });
  assert.equal(reads.filter(([load]) => load === 1).length, 1);
  return reads;
}

// Electric action convention of the balanced guide: sum over edges of F²/36.
// Only the booked bond changes. Keep both reciprocal flux readings exact.
function electricWork(move) {
  const {prior, outward} = move;
  return rational(outward.n ** 2n * prior.d ** 2n - prior.n ** 2n * outward.d ** 2n,
    36n * prior.d ** 2n * outward.d ** 2n);
}

function wind(prepared, orientation) {
  const state = restored(prepared);
  const ring = chart.faces[1];
  const loop = orientation === 1 ? [...ring, home] : [home, ...ring.slice(1).reverse(), home];
  for (let i = 1; i < loop.length; i++) {
    const crossing = book(state, "exchange", loop[i - 1], loop[i]);
    assert.deepEqual(crossing.before, [5, 0]);
    assert.equal(crossing.term.changeThirds, 3);
  }
  const wound = word(state);
  assert.deepEqual(wound.stocks, prepared.stocks);
  if (orientation === 1) assert.deepEqual(wound, source.wound.words[2]);
  return wound;
}

function calibrateSlope(prepared) {
  // Two fresh calibration copies start at the charged launch, one for each direction.
  return [-1, 1].map(direction => {
    const state = restored(prepared);
    const adjacent = path[path.indexOf(home) + direction];
    const crossing = book(state, "exchange", home, adjacent);
    return {orientation: direction, from: home, to: adjacent,
      flux_before_after: [showFraction(crossing.prior), showFraction(crossing.outward)],
      work: showFraction(electricWork(crossing))};
  });
}

function circulations(field) {
  return chart.faces.map(face => {
    let sum = rational(0);
    for (const [i, x] of face.entries()) {
      const y = face[(i + 1) % face.length];
      const value = field.read(x, y);
      assert.deepEqual(field.read(y, x), rational(-value.n, value.d));
      sum = rational(sum.n * value.d + value.n * sum.d, sum.d * value.d);
    }
    return showFraction(sum);
  });
}

function circuitWithLiveField(prepared, ticksAfter, retrace = false) {
  const moving = restored(prepared), parked = restored(prepared);
  const ring = chart.faces[1];
  const route = [...ring, home];
  if (retrace) route.push(...ring.slice().reverse());
  assert.equal(ticksAfter.length, route.length - 1);
  const hand = [clock(moving)];
  for (const [i, ticks] of ticksAfter.entries()) {
    const crossing = book(moving, "exchange", route[i], route[i + 1]);
    assert.deepEqual(crossing.before, [5, 0]);
    assert.equal(crossing.term.changeThirds, 3);
    book(parked, "withhold", route[i], route[i + 1]);
    for (const copy of [moving, parked]) {
      book(copy, "exchange", a, clockPeer);
      for (let k = 0; k < ticks; k++) copy.field.step();
    }
    hand.push(clock(moving));
    assert.equal(hand.at(-1), clock(parked));
  }
  const terminal = detector(moving);
  assert.deepEqual(terminal, detector(parked));
  assert.deepEqual(terminal[path.indexOf(home)], [1, -3]);
  const movingCirculations = circulations(moving.field);
  const heldCirculations = circulations(parked.field);
  if (retrace) assert.deepEqual(word(moving), word(parked));
  else assert.notDeepEqual(movingCirculations, heldCirculations);
  return {ticks_after_each_exchange: ticksAfter, retrace, clock: hand, home_load_and_charge: terminal[path.indexOf(home)],
    moving_circulations: movingCirculations, held_circulations: heldCirculations};
}

function surveyTurns(prepared) {
  const cases = [[-3, 4], [-1, 3], [0, 0], [1, 2], [2, -3]];
  const pairedSurveys = [], terminalFields = [];
  for (const [j, owner] of path.entries()) {
    const staged = restored(prepared);
    const start = path.indexOf(home), towardOwner = Math.sign(j - start);
    for (let i = start; i !== j; i += towardOwner) {
      book(staged, "exchange", path[i], path[i + towardOwner]);
    }
    const balanced = word(staged);
    assert.deepEqual(balanced, source.balanced.words[j]);
    for (const [turns, fieldSteps] of cases) {
      const state = restored(balanced);
      let location = j;
      for (let hop = 0; hop < Math.abs(turns) * path.length; hop++) {
        const next = (location + Math.sign(turns) + path.length) % path.length;
        const crossing = book(state, "exchange", path[location], path[next]);
        assert.deepEqual(crossing.before, [5, 0]);
        assert.equal(crossing.term.changeThirds, 3);
        location = next;
      }
      assert.equal(path[location], owner);
      assert.deepEqual(word(state).stocks, balanced.stocks);
      for (let i = 0; i < Math.abs(fieldSteps); i++) state.field.step(rational(1, 3), fieldSteps < 0);
      const before = word(state).field;
      state.field.step();
      const after = word(state).field;
      const magnetic = chart.faces.map(face => showFraction(state.field.faces.get(face.join(",")).magnetic));
      pairedSurveys.push([j, turns, fieldSteps, before, after]);
      terminalFields.push([j, turns, fieldSteps, after, magnetic]);
    }
  }
  return {turns_and_subsequent_field_steps: cases, preparations: pairedSurveys.length,
    paired_electric_surveys_sha256: hash(JSON.stringify(pairedSurveys)),
    terminal_electric_and_face_sha256: hash(JSON.stringify(terminalFields))};
}

function fly(prepared, order, flightOp, clockOp) {
  const state = restored(prepared);
  const hand = [clock(state)];
  let twiceWork = 0;
  for (const edge of order) {
    const move = book(state, flightOp, path[edge], path[edge + 1]);
    const work = electricWork(move);
    assert.equal(2n * work.n % work.d, 0n);
    twiceWork += Number(2n * work.n / work.d);
    const handMove = book(state, clockOp, a, clockPeer);
    assert.equal(handMove.term.changeThirds, 0);
    hand.push(clock(state));
  }
  const reads = detector(state);
  return {clock: hand, terminal_by_receiver: reads, hit: reads.findIndex(([load]) => load === 1),
    electric_work: showFraction(rational(twiceWork, 2))};
}

function* orders(edgesLeft, prefix = []) {
  if (!edgesLeft.length) yield prefix;
  for (const edge of edgesLeft)
    yield* orders(edgesLeft.filter(x => x !== edge), [...prefix, edge]);
}

const prepared = launch(0);
for (let branch = 1; branch < 4; branch++) assert.deepEqual(launch(branch), prepared);
const circuitFields = [[0,0,0,0,0,0], [1,1,1,1,1,1], [0,2,0,3,1,0],
  [0,0,0,0,0,9], [4,0,1,0,0,2]].map(ticks => circuitWithLiveField(prepared, ticks));
// Reverse every stock crossing before advancing the field. The positive erasure
// control restores the same material and electric records at equal hand counts.
circuitFields.push(circuitWithLiveField(prepared, [...Array(11).fill(0), 3], true));
const all = Array.from(orders([0, 1, 2, 3, 4]));
const hits = [], counts = Array(path.length).fill(0);
const changingHand = [1, 0, 1, 0, 1, 0];
const workPanels = [];
for (const orientation of [0, -1, 1]) {
  const start = orientation === 0 ? prepared : wind(prepared, orientation);
  const calibration = calibrateSlope(start);
  const panelHits = [], workCounts = {}, endOrders = [];
  for (const [i, order] of all.entries()) {
    const flight = fly(start, order, "exchange", "exchange");
    assert.deepEqual(flight.clock, changingHand);
    panelHits.push(flight.hit);
    const displacement = flight.hit - path.indexOf(home);
    assert.equal(flight.electric_work, showFraction(rational(orientation * displacement, 2)));
    workCounts[flight.electric_work] = (workCounts[flight.electric_work] ?? 0) + 1;
    if (i === 0 || i === all.length - 1) endOrders.push({hit: flight.hit, electric_work: flight.electric_work});
    if (orientation === 0) {
      counts[flight.hit]++;
      hits.push(flight.hit);
    } else assert.equal(flight.hit, hits[i]);
  }
  workPanels.push({orientation, calibration, orders_compared: panelHits.length,
    hit_sequence_sha256: hash(JSON.stringify(panelHits)), work_totals: workCounts,
    ascending_descending: endOrders});
}
const leftFirst = fly(prepared, all[0], "exchange", "exchange");
const rightFirst = fly(prepared, all.at(-1), "exchange", "exchange");
const parked = fly(prepared, all[0], "withhold", "exchange");
const stoppedClock = fly(prepared, all[0], "exchange", "withhold");
assert.deepEqual(parked.clock, changingHand);
assert.equal(parked.hit, 2);
assert.deepEqual(stoppedClock.clock, [1, 1, 1, 1, 1, 1]);
assert.equal(stoppedClock.hit, leftFirst.hit);
const output = {run: source.run, release: JSON.parse(manifestText).release, manifest_sha256: source.manifest_sha256,
  wiring_sha256: source.wiring_sha256, preparation_sha256: hash(sourceText),
  collider_commit: revision, wasm_sha256: hash(binary), reader_sha256: hash(normalized(reader)),
  birth_owners: [a, b], birth_service_address: source.replica_birth_rank_address, path, launch: home,
  clock_owners: [a, clockPeer], services_per_edge: 1, orders: all.length,
  hits_lexicographic_edge_order: hits, endpoint_totals: counts, winding_comparisons: workPanels,
  circuit_field_readings: circuitFields, completed_turn_surveys: surveyTurns(prepared),
  left_to_right: leftFirst, right_to_left: rightFirst, transport_held: parked, clock_held: stoppedClock};
if (mode === "--write") writeFileSync(local("flight.json"), JSON.stringify(output, null, 2) + "\n");
else assert.deepEqual(output, JSON.parse(normalized(local("flight.json"))));
console.log("Clock comparisons and all " + all.length + " charged service orders verified: " + counts.join(", "));
