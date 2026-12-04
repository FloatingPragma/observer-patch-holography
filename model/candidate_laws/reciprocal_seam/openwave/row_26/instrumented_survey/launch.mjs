// Restore every source stock and put a signed, source-independent winding on one face.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import {
  ElectricField,
  materialTerms,
  rational,
  showFraction,
} from "../../../../../../../large-defect-collider/docs/LSS/electric-field.js";

const directory = new URL(
  "../../../../../../../large-defect-collider/docs/LSS/",
  import.meta.url,
);
const binary = readFileSync(new URL("engine/lss.wasm", directory));
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const request = JSON.parse(readFileSync(0, "utf8"));
const {
  faces,
  edges,
  owners,
  primary_pairs,
  birth_pairs,
  primary_openings,
  installations,
  instrument_faces,
} = request;
const allOwners = [...new Set(edges.flat())];
const load = (id) => (id === 0 ? 0 : id === 6 ? 2 : 1);
const sideKey = (a, b) => (a < b ? a + "_" + b : b + "_" + a);
const edgesOf = (f) => f.map((a, i) => [a, f[(i + 1) % f.length]]);
const readF = (field, a, b) => showFraction(field.read(a, b));
const raw = (field) => edges.map(([a, b]) => readF(field, a, b));
const stocksFrom = (table) =>
  new Map(allOwners.map((a) => [BigInt(a), table.get(a) ?? 4]));
const digest = createHash("sha256");
const sourceBonds = new Set(birth_pairs.map(([a, b]) => sideKey(a, b)));
function exchange(field, stocks, a, b) {
  const receipt = field.compare(kernel, "exchange", stocks, a, b, 0);
  assert.equal(receipt.term.amplitudeHalves, 2);
}
function pulse(field, stocks, j, orientation) {
  const [start, spare] = installations[j];
  const chosen = faces[instrument_faces[j]];
  const i = chosen.indexOf(start);
  let f = [...chosen.slice(i), ...chosen.slice(0, i)];
  if (orientation < 0) f = [f[0], ...f.slice(1).reverse()];
  const tour = edgesOf(f);
  for (const [a, b] of tour) exchange(field, stocks, a, b);
  exchange(field, stocks, start, spare);
  for (const [a, b] of tour.toReversed()) exchange(field, stocks, b, a);
  exchange(field, stocks, start, spare);
}
function pilots(q) {
  const result = stocksFrom(q);
  for (const [a, b] of installations) {
    assert(!owners.includes(a) && !owners.includes(b));
    result.set(BigInt(a), 4);
    result.set(BigInt(b), 5);
  }
  return result;
}
const signatures = installations.map((inst, j) => {
  const field = new ElectricField(edges);
  const stocks = pilots(new Map());
  pulse(field, stocks, j, 1);
  const obs = raw(field).map(Number);
  const used = new Set(
    edgesOf(faces[instrument_faces[j]]).map(([a, b]) => sideKey(a, b)),
  );
  assert(
    obs.every(
      (v, k) => Math.abs(v) === (used.has(sideKey(...edges[k])) ? 3 : 0),
    ),
  );
  return obs;
});
// Enumerate the sharp guard inputs followed by every distinct permitted
// pair of stock exits of the supplied primary Book. The extra coin copies
// of an exit are untouched by the subsequent exchange experiment.
let fineCount = 0,
  exits = 0,
  loops = 0;
function verifyOpening(input) {
  fineCount++;
  let prior = [{ loads: input, flux: edges.map(() => 0) }];
  for (const [a, b] of primary_pairs) {
    const na = owners.indexOf(a),
      nb = owners.indexOf(b);
    const e = edges.findIndex((x) => sideKey(...x) === sideKey(a, b));
    assert(e >= 0);
    const next = [];
    for (const { loads, flux } of prior) {
      const terms = materialTerms(kernel, "repair", loads[na], loads[nb]);
      const distinct = new Set();
      for (const t of terms) {
        assert.equal(
          load(t.left) !== load(loads[na]),
          sourceBonds.has(sideKey(a, b)),
        );
        const key = [t.left, t.right, t.changeThirds].join(",");
        if (distinct.has(key)) continue;
        distinct.add(key);
        const l = loads.slice(),
          v = flux.slice();
        l[na] = t.left;
        l[nb] = t.right;
        v[e] += (a < b ? 1 : -1) * t.changeThirds;
        next.push({ loads: l, flux: v });
      }
    }
    prior = next;
  }
  for (const { loads, flux } of prior) {
    exits++;
    const q = new Map(owners.map((a, i) => [a, loads[i]]));
    for (let j = 0; j < installations.length; j++) {
      const field = new ElectricField(
        edges,
        [],
        edges.map(([a, b], i) => [a, b, rational(flux[i])]),
      );
      const stocks = pilots(q);
      const before = new Map(stocks);
      pulse(field, stocks, j, 1);
      assert.deepEqual(stocks, before);
      assert.deepEqual(
        raw(field).map((v, i) => Number(v) - flux[i]),
        signatures[j],
      );
      pulse(field, stocks, j, -1);
      assert.deepEqual(stocks, before);
      assert.deepEqual(raw(field).map(Number), flux);
      loops += 2;
    }
    digest.update(JSON.stringify([input, loads, flux]));
  }
}
for (const word of primary_openings) {
  let inputs = [[]];
  for (const w of word)
    inputs = inputs.flatMap((q) =>
      (w === 0 ? [0] : w === 2 ? [6] : [1, 2, 3, 4, 5]).map((v) => [...q, v]),
    );
  inputs.forEach(verifyOpening);
}
assert.equal(fineCount, 132);
function trace(j, sign, off, hold, train = false) {
  const active = faces.filter((_, i) => i !== off);
  const field = new ElectricField(
    edges,
    active,
    edges.map(([a, b], i) => [a, b, rational(request.archived_field[i])]),
  );
  const stocks = pilots(new Map()),
    original = new Map(stocks);
  const result = [];
  if (sign) pulse(field, stocks, j, sign);
  for (let tick = 0; tick <= request.last; tick++) {
    if (train && tick === request.spacing && sign)
      pulse(field, stocks, j, -sign);
    result.push(raw(field));
    if (tick !== request.last && !(hold && tick === 1)) field.step();
  }
  assert.deepEqual(stocks, original);
  return result;
}
const runs = installations.map((_, j) => {
  const traces = {};
  for (const [name, off, hold, train] of [
    ["normal", -1, false, false],
    ["opposite", -1, false, false],
    ["train", -1, false, true],
    ["hold", -1, true, false],
    ...installations.flatMap((_, i) =>
      i === j
        ? []
        : [
            [String(i), instrument_faces[i], false, false],
            ["hold" + i, instrument_faces[i], true, false],
          ],
    ),
  ]) {
    traces[name] = {
      marked: trace(j, name === "opposite" ? -1 : 1, off, hold, train),
      blank: trace(j, 0, off, hold, false),
    };
  }
  return traces;
});
const chargeControl = [];
for (const guard of Object.keys(request.guard_taps).map(Number)) {
  const field = new ElectricField(edges);
  const stocks = pilots(new Map());
  const tap = request.guard_taps[String(guard)].find(
    ([, b]) => !owners.includes(b),
  );
  const [a, b] = tap;
  stocks.set(BigInt(a), 4);
  stocks.set(BigInt(b), 1);
  const original = new Map(stocks);
  exchange(field, stocks, a, b);
  const outward = request.guard_taps[String(guard)].map(([u, v]) =>
    Number(readF(field, u, v)),
  );
  assert.equal(
    outward.reduce((x, y) => x + y, 0),
    1,
  );
  exchange(field, stocks, a, b);
  assert.deepEqual(original, stocks);
  assert(raw(field).every((x) => x === "0"));
  chargeControl.push({ guard, tap, outward });
}
process.stdout.write(
  JSON.stringify({
    kernel_sha256: createHash("sha256").update(binary).digest("hex"),
    electric_reader_sha256: createHash("sha256")
      .update(readFileSync(new URL("electric-field.js", directory)))
      .digest("hex"),
    fineCount,
    exits,
    loops,
    exit_sha256: digest.digest("hex"),
    signatures,
    chargeControl,
    runs,
  }),
);
