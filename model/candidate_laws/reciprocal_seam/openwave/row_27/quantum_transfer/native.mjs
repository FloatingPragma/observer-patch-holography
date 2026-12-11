// Acquire signed gate and field records on the three enrolled Collider faces.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const request = JSON.parse(readFileSync(0, "utf8"));
const root = resolve(process.argv[2], "docs/LSS");
const binary = readFileSync(resolve(root, "engine/lss.wasm"));
const reader = resolve(root, "electric-field.js");
const digest = data => createHash("sha256").update(data).digest("hex");
assert.equal(digest(binary), request.wasm_sha256);
assert.equal(digest(readFileSync(reader, "utf8").replaceAll("\r\n", "\n")), request.reader_sha256);
const { ElectricField, materialTerms, rational, showFraction } = await import(pathToFileURL(reader));
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const { edges, faces } = request;
const initial = edges.map(([a, b], i) => [a, b, rational(...request.gradient[i])]);
const diff = (a, b) => rational(a.n * b.d - b.n * a.d, a.d * b.d);
const checkedParked = new Set();

function checkParked(stocks) {
  for (const [a, b] of edges) {
    const left = stocks.get(BigInt(a)), right = stocks.get(BigInt(b));
    const key = left + "," + right;
    if (checkedParked.has(key)) continue;
    for (const operation of ["repair", "withhold"]) {
      assert.deepEqual(materialTerms(kernel, operation, left, right), [{
        left, right, amplitudeHalves: 2, coin: null, collar: null, changeThirds: 0,
      }]);
    }
    checkedParked.add(key);
  }
}

function prepare() {
  const field = new ElectricField(edges, faces, initial);
  const stocks = new Map(request.stocks.map(([p, word]) => [BigInt(p), word]));
  const [a, b] = request.birth.map(BigInt);
  const branches = materialTerms(kernel, "repair", stocks.get(a), stocks.get(b));
  assert.equal(branches.reduce((sum, t) => sum + t.amplitudeHalves ** 2, 0), 4);
  const branch = branches.findIndex(t => t.left === 5 && t.right === 4 && t.coin === 0);
  const birth = field.compare(kernel, "repair", stocks, a, b, branch);
  assert.equal(birth.term.changeThirds, -3);
  for (const [p, word] of stocks) {
    assert.equal(showFraction(field.enclosed([p])), String(kernel.electric_charge_thirds(word)));
  }
  checkParked(stocks);
  return {field, stocks, branches, branch};
}

function exchange(field, stocks, [a, b]) {
  const x = stocks.get(BigInt(a)), y = stocks.get(BigInt(b));
  const delta = kernel.electric_charge_thirds(y) - kernel.electric_charge_thirds(x);
  assert.deepEqual(materialTerms(kernel, "exchange", x, y), [{
    left: y, right: x, amplitudeHalves: 2, coin: null, collar: null, changeThirds: delta,
  }]);
  const move = field.compare(kernel, "exchange", stocks, a, b, 0);
  assert.equal(showFraction(diff(move.outward, move.prior)), String(delta));
  assert.equal(showFraction(move.outward), showFraction(rational(-move.peer.n, move.peer.d)));
  for (const p of [a, b]) {
    assert.equal(showFraction(field.enclosed([p])), String(kernel.electric_charge_thirds(stocks.get(BigInt(p)))));
  }
  checkParked(stocks);
  return [a, b, x, y, delta];
}

const prep = prepare();
const stockLog = {};
const gate = request.scatterer;
const scatterMoves = [exchange(prep.field, prep.stocks, gate), exchange(prep.field, prep.stocks, gate)];
const clocks = [];
for (const clock of request.clock_preparations) {
  const [a, b] = clock.edge;
  assert.ok(edges.some(([u, v]) => (u === a && v === b) || (u === b && v === a)));
  const init = edges.map(([u, v], i) => [u, v, rational(...clock.gradient[i])]);
  const field = new ElectricField(edges, faces, init);
  const stocks = new Map(clock.stocks.map(([p, word]) => [BigInt(p), word]));
  for (const [p, word] of stocks) {
    assert.equal(showFraction(field.enclosed([p])), String(kernel.electric_charge_thirds(word)));
  }
  checkParked(stocks);
  for (const [left, right] of [[1, 2], [2, 1]]) {
    assert.deepEqual([stocks.get(BigInt(a)), stocks.get(BigInt(b))], [left, right]);
    for (const op of ["withhold", "repair"]) {
      const read = field.compare(kernel, op, stocks, a, b, 0);
      assert.deepEqual(read.term, {
        left, right, amplitudeHalves: 2, coin: null, collar: null, changeThirds: 0,
      });
      assert.equal(showFraction(read.prior), showFraction(read.outward));
    }
    assert.deepEqual(exchange(field, stocks, [a, b]), [a, b, left, right, 0]);
  }
  clocks.push([a, b]);
}

function measure(h, kind, requested) {
  const { field, stocks } = prepare();
  const original = new Map(stocks);
  const operations = request.bookings[kind] ?? {};
  const log = [];
  if (kind === "contact") log.push(exchange(field, stocks, gate));
  const frames = {};
  const last = Math.max(...requested);
  for (let t = 1; t <= last; t++) {
    if (operations[t]) log.push(exchange(field, stocks, operations[t]));
    const wanted = requested.includes(t);
    // At a sampled comparison each seam owner reads just after the material
    // operation and again after the field step. Matched replicas supply these
    // records. Copying an intermediate field word during the coherent read
    // would change the experiment.
    const before = wanted ? edges.map(([a, b]) => field.read(a, b)) : [];
    field.step(h);
    if (wanted) {
      const values = edges.map(([a, b], i) => {
        const x = field.read(a, b), peer = field.read(b, a);
        assert.equal(showFraction(x), showFraction(rational(-peer.n, peer.d)));
        return [showFraction(x), showFraction(diff(x, before[i]))];
      });
      frames[t] = values;
    }
  }
  if (kind !== "contact") assert.deepEqual(stocks, original);
  if (kind in stockLog) assert.deepEqual(stockLog[kind], log);
  stockLog[kind] = log;
  return frames;
}

const clocksToRead = request.samples;
const tables = {};
for (const denominator of [3, 4]) {
  const panels = {};
  for (const [kind, times] of Object.entries(clocksToRead)) {
    panels[kind] = measure(rational(1, denominator), kind, times);
  }
  tables[denominator] = panels;
}
process.stdout.write(JSON.stringify({
  tables, stock_log: stockLog, birth_branches: prep.branches, retained_birth: prep.branch,
  scatter_moves: scatterMoves, verified_clock_contacts: clocks,
}));
