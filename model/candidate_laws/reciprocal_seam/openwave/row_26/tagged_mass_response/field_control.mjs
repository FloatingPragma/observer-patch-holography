// Replay the four prepared matter words, three charged tours and all observer marks in the Collider.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

if (process.argv.length !== 3) throw new Error("Usage: node field_control.mjs PATH_TO_COLLIDER");
const input = (name) => resolve(process.argv[2], "docs", "LSS", name);
const digest = (data) => createHash("sha256").update(data).digest("hex");
const kernelBytes = readFileSync(input("engine/lss.wasm"));
const reader = readFileSync(input("electric-field.js"), "utf8").replaceAll("\r\n", "\n");
const cameraBytes = readFileSync(input("data/player-electric/face.json"));
assert.equal(digest(kernelBytes), "a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0");
assert.equal(digest(reader), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
assert.equal(digest(cameraBytes), "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4");
const { ElectricField, materialTerms, rational, showFraction } = await import(pathToFileURL(input("electric-field.js")));
const kernel = (await WebAssembly.instantiate(kernelBytes)).instance.exports;
const camera = JSON.parse(cameraBytes);
const report = JSON.parse(readFileSync(new URL("./field-control.json", import.meta.url)));
assert.equal(camera.release, report.release);
assert.equal(camera.run, report.run);
assert.equal(digest(cameraBytes), report.camera_sha256);
const rows = new Map(camera.nodes.map((r) => [r[0],r]));
const birth = 1597149965, neutral = 1597149967, lower = 1597149962;
const donors = [birth,1597149957,1597149959,1597149956];
const rim = [lower,1597149963,1597149960,1597150008,1597150011,1597150009];
const successive = (list) => list.slice(0,-1).map((u,i) => [u,list[i+1]]);
const cyclic = (face) => successive([...face,face[0]]);
function faceFrom(a,b) {
  const face = [a];
  while (b !== face[0]) {
    assert(!face.includes(b) && face.length < 6);
    const port = rows.get(a)[4].indexOf(b);
    assert(port >= 0);
    const reverse = rows.get(a)[5][port], row = rows.get(b);
    assert.equal(row[4][reverse],a);
    assert.notEqual(row[6][reverse] >> 4,3);
    assert.notEqual(rows.get(a)[6][port] >> 4,3);
    face.push(b);
    [a,b] = [b,row[4][(reverse+1)%3]];
  }
  assert.equal(face.length,6);
  const firstPort = rows.get(b)[4].indexOf(a);
  const lastPort = rows.get(a)[4].indexOf(b);
  assert(firstPort >= 0 && lastPort >= 0);
  assert.equal(rows.get(a)[5][lastPort],firstPort);
  assert.notEqual(rows.get(a)[6][lastPort] >> 4,3);
  assert.notEqual(rows.get(b)[6][firstPort] >> 4,3);
  assert.equal(rows.get(b)[4][(firstPort+1)%3],face[1]);
  return face;
}
const second = faceFrom(rim[5],rim[4]);
const faces = [faceFrom(rim[0],rim[1]),second,faceFrom(second[4],second[3])];
assert.deepEqual(faces[0],rim);
assert.deepEqual(faces,report.faces);
const taps = faces.slice(1).map((f) => [f[2],f[3]]);
assert.deepEqual(taps,report.receiver_seams);
const destinations = [neutral,...[...rows.get(neutral)[4]].sort((a,b) => a-b)];
assert.deepEqual(destinations,report.neutral_word_order);
assert.equal(rows.get(birth)[6][rows.get(birth)[4].indexOf(neutral)],18);
const moves = [[birth,neutral],[birth,lower],...destinations.slice(1).map((u) => [neutral,u])];
const rawEdges = [...faces.flatMap(cyclic),...successive(donors),...moves];
const edges = [...new Map(rawEdges.map(([a,b]) => {
  const pair = a<b ? [a,b] : [b,a];
  return [pair.join(","),pair];
})).values()];
const initial = successive(donors).map(([a,b],n) => [a,b,rational(n-3)]);
const charges = [0,1,1,1,0,-3,-3];
const schedules = {out_and_back:[1,-1,1,-1,1,-1], forward:[1,1,1,1,1,1], reverse:[-1,-1,-1,-1,-1,-1]};

function prepare(destination, schedule, active) {
  const field = new ElectricField(edges,active,initial);
  const stocks = new Map(edges.flat().map((u) => [BigInt(u),0]));
  stocks.set(BigInt(birth),6);
  donors.slice(1).forEach((u,i) => stocks.set(BigInt(u),i+1));
  const branch = materialTerms(kernel,"repair",6,0).findIndex((t) => t.left===5 && t.right===4 && t.coin===0);
  assert(branch>=0);
  field.compare(kernel,"repair",stocks,birth,neutral,branch);
  const swap = (a,b) => {
    const reading = field.compare(kernel,"exchange",stocks,a,b,0);
    assert.equal(reading.term.amplitudeHalves,2);
    for (const owner of [a,b]) {
      assert.equal(showFraction(field.enclosed([owner])),String(charges[stocks.get(BigInt(owner))]));
    }
  };
  swap(birth, lower);
  if (destination !== neutral) swap(neutral,destination);
  const opening = [...stocks];
  let at=0;
  for (const direction of schedule) {
    const next = (at+direction+rim.length)%rim.length;
    assert.equal(stocks.get(BigInt(rim[at])),5);
    assert.equal(stocks.get(BigInt(rim[next])),0);
    swap(rim[at],rim[next]);
    at=next;
  }
  assert.equal(at,0);
  assert.deepEqual([...stocks],opening);
  return field;
}

function* localHand(i) {
  const face = faces[i+1], links = cyclic(face);
  const reference = new ElectricField(links,[face],links.map(([a,b]) => [a,b,rational(1)]));
  let old = reference.read(...taps[i]);
  while (true) {
    const now = reference.read(...taps[i]);
    const difference = rational(3n*(now.n*old.d-old.n*now.d),now.d*old.d);
    yield [showFraction(now),showFraction(difference)];
    old = now;
    reference.step();
  }
}

// Calibrate both receivers through the extra far reference mark in the offset control.
const clockMaps = taps.map((_, i) => {
  const hand = localHand(i), byWord = new Map();
  for (let mark=0; mark<=9; mark++) {
    const word = hand.next().value.join(",");
    assert(!byWord.has(word));
    byWord.set(word, mark);
  }
  return byWord;
});

function acquire(field, leads) {
  const hands = taps.map((_, i) => localHand(i));
  const tapes = taps.map(() => new Map());
  for (const [i, lead] of leads.entries()) {
    for (let advance=0; advance<lead; advance++) hands[i].next();
  }
  for (let appointment=0; appointment<9; appointment++) {
    for (const [i, tap] of taps.entries()) {
      const word = hands[i].next().value;
      const mark = clockMaps[i].get(word.join(","));
      assert(Number.isInteger(mark) && mark>=leads[i] && mark<leads[i]+9);
      assert(!tapes[i].has(mark));
      tapes[i].set(mark, {word, signal:field.read(...tap)});
    }
    field.step();
  }
  for (const tape of tapes) assert.equal(tape.size,9);
  return tapes;
}

function firstDepartures(trial, sham) {
  return trial.map((tape,i) => {
    for (const mark of [...tape.keys()].sort((a,b) => a-b)) {
      const x = tape.get(mark).signal, y = sham[i].get(mark).signal;
      const difference = rational(x.n*y.d-y.n*x.d,x.d*y.d);
      if (difference.n!==0n) return [mark, showFraction(difference)];
    }
    return [null, null];
  });
}

for (const destination of destinations) {
  const matched = {}, advanced = {};
  for (const [mode, schedule] of Object.entries(schedules)) {
    for (const [aperture, active] of [["live",faces],["middle_shuttered",[faces[0],faces[2]]]]) {
      const field = prepare(destination,schedule,active);
      const energyNumerator = edges.reduce((sum,[a,b]) => {
        const flux = field.read(a,b);
        assert.equal(flux.d,1n);
        return sum + flux.n**2n;
      },0n);
      assert.equal(showFraction(rational(energyNumerator,18n)),report.field_energy[mode]);
      const recorded = report.raw_flux_by_local_mark[mode][aperture];
      assert.equal(recorded.length,9);
      const tapes = acquire(field,[0,0]);
      for (const [i,tape] of tapes.entries()) {
        assert.equal(report.local_clock_words[i].length,9);
        for (const [mark,{word,signal}] of tape) {
          assert.deepEqual(word,report.local_clock_words[i][mark]);
          assert.equal(showFraction(signal),recorded[mark][i]);
        }
      }
      if (aperture === "live") matched[mode] = tapes;
    }
    if (mode === "forward" || mode === "out_and_back") {
      advanced[mode] = acquire(prepare(destination,schedule,faces),[0,1]);
    }
  }
  const departures = firstDepartures(matched.forward, matched.out_and_back);
  assert.deepEqual(departures, report.first_local_marks.map((m,i) => [m,report.positive_first_signed_flux[i]]));
  const control = report.far_reference_one_turn_ahead;
  assert.deepEqual(firstDepartures(advanced.forward, advanced.out_and_back),
                   control.first_local_marks.map((m,i) => [m,control.first_signed_flux[i]]));
}
console.log("Collider replay passed for four source words, three tours, both shutters and the offset local clock.");
