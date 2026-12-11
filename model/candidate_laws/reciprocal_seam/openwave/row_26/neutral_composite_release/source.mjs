// Acquire the writer's reciprocal gate records with the Collider electric engine.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const request = JSON.parse(readFileSync(0, "utf8"));
const root = resolve(process.argv[2], "docs/LSS");
const binary = readFileSync(resolve(root, "engine/lss.wasm"));
const reader = resolve(root, "electric-field.js");
const hash = data => createHash("sha256").update(data).digest("hex");
assert.equal(hash(binary), request.wasm_sha256);
assert.equal(hash(readFileSync(reader, "utf8").replaceAll("\r\n", "\n")), request.reader_sha256);
const { ElectricField, materialTerms, rational, showFraction } = await import(pathToFileURL(reader));
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const initial = request.edges.map(([a, b, n, d]) => [a, b, rational(n, d)]);
const edges = initial.map(([a, b]) => [a, b]);
const original = new Map(request.stocks.map(([a, v]) => [BigInt(a), v]));
const readings = {};
for (const [name, path] of Object.entries(request.walks)) {
  const field = new ElectricField(edges, [], initial);
  const stocks = new Map(original);
  const walk = owners => {
    const records = [];
    for (let j = 1; j < owners.length; j++) {
      const a = BigInt(owners[j - 1]), b = BigInt(owners[j]);
      assert.deepEqual([stocks.get(a), stocks.get(b)], [1, 0]);
      const move = field.compare(kernel, "exchange", stocks, a, b, 0);
      assert.deepEqual([move.term.left, move.term.right, move.term.amplitudeHalves], [0, 1, 2]);
      assert.equal(showFraction(move.outward), showFraction(rational(-move.peer.n, move.peer.d)));
      for (const owner of [a, b]) {
        assert.equal(showFraction(field.enclosed([owner])), String(kernel.electric_charge_thirds(stocks.get(owner))));
      }
      records.push([showFraction(move.prior), showFraction(move.outward)]);
    }
    return records;
  };
  const swaps = walk(path);
  assert.deepEqual(stocks, original);
  const final = edges.map(([a, b]) => showFraction(field.read(a, b)));
  walk([...path].reverse());
  assert.deepEqual(stocks, original);
  assert.deepEqual(edges.map(([a, b]) => showFraction(field.read(a, b))), initial.map(row => showFraction(row[2])));
  readings[name] = { swaps, final };
}
// Each isolated full exchange is the signed native unitary S, with amplitude +1
// on every input. An electric dwell during the routing would add phases.
for (let l = 0; l < 7; l++) for (let r = 0; r < 7; r++) {
  const [term] = materialTerms(kernel, "exchange", l, r);
  assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.changeThirds],
    [r, l, 2, kernel.electric_charge_thirds(r) - kernel.electric_charge_thirds(l)]);
}
const edgeKey = (a, b) => [Math.min(a, b), Math.max(a, b)].join("/");
const restoration = {};
for (const [name, {writer, vacancy, support, circuit, swaps}] of Object.entries(request.bookings)) {
  // Give every initial owner an independent symbolic charge. Follow its token
  // and its signed coefficient on every absolute link through the complete route.
  const owners = [...original.keys()].map(Number);
  const tokens = new Map(owners.map(p => [p, p]));
  const coefficients = new Map(edges.map(([a, b]) => [edgeKey(a, b), new Map()]));
  for (const [a, b] of swaps) {
    const x = tokens.get(a), y = tokens.get(b), sign = a < b ? 1 : -1;
    const row = coefficients.get(edgeKey(a, b));
    row.set(x, (row.get(x) || 0) - sign);
    row.set(y, (row.get(y) || 0) + sign);
    tokens.set(a, y);
    tokens.set(b, x);
  }
  const signs = new Map(circuit.map((a, i) => {
    const b = circuit[(i + 1) % circuit.length];
    return [edgeKey(a, b), a < b ? 1 : -1];
  }));
  for (const p of owners) {
    assert.equal(tokens.get(p), p);
    for (const [key, row] of coefficients) {
      const expected = (signs.get(key) || 0) * (Number(p === vacancy) - Number(p === writer));
      assert.equal(row.get(p) || 0, expected || 0);
    }
  }
  // The two orthogonal words below may carry separate untouched reference
  // labels. The symbolic action also covers their superpositions and mixtures.
  const words = [[1, 2, 5, 1, 2, 3, 5, 3], [3, 5, 3, 2, 1, 5, 2, 1]];
  for (const word of words) {
    const field = new ElectricField(edges, [], initial);
    const stocks = new Map(original);
    support.forEach((v, i) => stocks.set(BigInt(v), word[i]));
    let prefix = 0;
    const path = request.target_path;
    for (let i = 0; i < path.length; i++) {
      const a = path[i], b = path[(i + 1) % path.length];
      prefix += kernel.electric_charge_thirds(stocks.get(BigInt(a)));
      assert.equal(showFraction(field.read(a, b)), "0");
      field.write(a, b, rational(prefix));
    }
    assert.equal(prefix, 0);
    const stamp = new Map(stocks);
    const before = edges.map(([a, b]) => field.read(a, b));
    assert.equal(stocks.get(BigInt(writer)), 1);
    assert.equal(stocks.get(BigInt(vacancy)), 0);
    const inverse = [...swaps].reverse().map(([a, b]) => [b, a]);
    for (const [booking, multiplier] of [[swaps, -1], [inverse, 0]]) {
      for (const [a, b] of booking) field.compare(kernel, "exchange", stocks, a, b, 0);
      assert.deepEqual(stocks, stamp);
      for (const p of owners) {
        assert.equal(showFraction(field.enclosed([p])), String(kernel.electric_charge_thirds(stocks.get(BigInt(p)))));
      }
      for (const [i, [a, b]] of edges.entries()) {
        const x = before[i], shift = multiplier * (signs.get(edgeKey(a, b)) || 0);
        assert.equal(showFraction(field.read(a, b)), showFraction(rational(x.n + BigInt(shift) * x.d, x.d)));
      }
    }
  }
  restoration[name] = words.length;
}
process.stdout.write(JSON.stringify({readings, restoration}));
