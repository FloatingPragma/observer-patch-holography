// Terminal pair loads and outer cuts on the same dressed links as the current.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync, writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [option, collider, action] = process.argv.slice(2);
assert.ok(option === "--collider" && collider && ["--verify", "--write"].includes(action),
  "Usage: node reader.mjs --collider PATH --verify|--write");
const json = name => JSON.parse(readFileSync(new URL(name, import.meta.url), "utf8"));
const hash = value => createHash("sha256").update(value).digest("hex");
const native = json("../native.json"), companion = json("../companion.json");
const source = resolve(collider, "docs/LSS"), reader = resolve(source, "electric-field.js");
const binary = readFileSync(resolve(source, "engine/lss.wasm"));
assert.equal(hash(binary), native.wasm_sha256);
assert.equal(hash(readFileSync(reader, "utf8").replaceAll("\r\n", "\n")), native.reader_sha256);
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField, materialTerms, rational, showFraction} = await import(pathToFileURL(reader).href);
const charge = Array.from({length: 7}, (_, s) => kernel.electric_charge_thirds(s));
const loads = native.load;
const ring = native.target_ring, period = ring.length;
const mod = n => ((n % period) + period) % period;
assert.equal(period, 10);
assert.deepEqual(ring, companion.target_ring);
assert.deepEqual(native.edges, companion.edges);
assert.deepEqual(native.sites, companion.sites);

function pairWords(outwardThirds) {
  const words = [];
  for (let a = 0; a < 7; a++) for (let b = 0; b < 7; b++) {
    if (loads[a] + loads[b] === 1 && charge[a] + charge[b] === outwardThirds) {
      words.push([a, b]);
    }
  }
  return words;
}

function start(home) {
  const initial = native.edges.map(([a, b], i) =>
    [a, b, rational(...home.field[i].split("/").map(BigInt))]);
  return {
    stocks: new Map(native.sites.map((a, i) => [BigInt(a), home.stocks[i]])),
    field: new ElectricField(native.edges, [], initial),
  };
}

// For either terminal matching the internal edge is absent from each outward cut.
function checkMatching(state, holder, stock) {
  for (const parity of [0, 1]) for (let j = parity; j < period; j += 2) {
    const pair = [ring[j], ring[mod(j + 1)]];
    const occupied = pair.includes(holder);
    assert.equal(pair.reduce((s, a) => s + loads[state.stocks.get(BigInt(a))], 0), Number(occupied));
    const cut = state.field.boundary(pair);
    for (const [a, b, flux] of cut) {
      assert.deepEqual(state.field.read(b, a), rational(-flux.n, flux.d));
    }
    assert.deepEqual(state.field.enclosed(pair), rational(occupied ? charge[stock] : 0));
  }
}

function nativeWalk(home, stock) {
  const base = start(home);
  const initialRim = ring.map((a, j) => base.field.read(a, ring[mod(j + 1)]));
  const seen = new Set();
  for (const step of [-1, 1]) {
    const state = start(home);
    for (let n = 0; Math.abs(n) <= 21; n += step) {
      const r = mod(n), holder = ring[r], winding = Math.floor(n / period);
      assert.equal(state.stocks.get(BigInt(holder)), stock);
      checkMatching(state, holder, stock);
      const rim = ring.map((a, j) => {
        const flux = state.field.read(a, ring[mod(j + 1)]);
        const initial = initialRim[j];
        const traversals = winding + Number(j < r);
        assert.deepEqual(flux, rational(initial.n - BigInt(charge[stock] * traversals) * initial.d, initial.d));
        return showFraction(flux);
      });
      seen.add(JSON.stringify([holder, rim[r]]));
      if (Math.abs(n) === 21) break;
      const peer = ring[mod(n + step)];
      const pair = [holder, peer];
      const before = state.field.boundary(pair);
      const comparison = state.field.compare(kernel, "exchange", state.stocks, ...pair, 0);
      assert.deepEqual(comparison.before, [stock, 0]);
      assert.deepEqual([comparison.term.left, comparison.term.right, comparison.term.amplitudeHalves], [0, stock, 2]);
      assert.deepEqual(state.field.boundary(pair), before);
    }
  }
  return seen.size;
}

const negative = pairWords(-3), neutral = pairWords(0);
assert.deepEqual(negative, [[0, 5], [5, 0]]);
assert.deepEqual(neutral, [[0, 4], [4, 0]]);
for (const [a, b] of [...negative, ...neutral]) {
  const terms = materialTerms(kernel, "exchange", a, b);
  assert.equal(terms.length, 1);
  assert.deepEqual([terms[0].left, terms[0].right, terms[0].amplitudeHalves], [b, a, 2]);
  const held = materialTerms(kernel, "withhold", a, b);
  assert.equal(held.length, 1);
  assert.deepEqual([held[0].left, held[0].right, held[0].changeThirds], [a, b, 0]);
}
const negativeWords = nativeWalk(native.connector.home, 5);
const neutralWords = nativeWalk(companion.route.home, 4);
assert.deepEqual([negativeWords, neutralWords], [43, 10]);

// Numerators over 4 * 9^2. The matching coin has probability 1/2.
// The signs are the two eigenvalues of the oriented imaginary bond coherence.
const g = n => n === 0 ? 7 : Math.abs(n) === 1 ? 4 : 0;
const pointer = {};
for (const [plate, coherence] of [["forward", 1], ["backward", -1], ["end_marked", 0]]) {
  const bins = Array.from({length: period}, () => [0, 0]);
  for (let n = -2; n <= 1; n++) for (const [i, sign] of [1, -1].entries()) {
    bins[mod(n)][i] += g(n) ** 2 + g(n + 1) ** 2 + 2 * sign * coherence * g(n) * g(n + 1);
  }
  assert.equal(bins.flat().reduce((s, v) => s + v), 324);
  pointer[plate] = bins;
}
const output = {
  release: native.release, run: native.run, manifest_sha256: native.manifest_sha256,
  collider_commit: native.collider_commit, wasm_sha256: native.wasm_sha256, reader_sha256: native.reader_sha256,
  source_owners: native.birth.owners, source_service_rank: native.birth.service_rank,
  ring_owners: ring, one_load_pair_words: {minus_three_thirds: negative, zero_thirds: neutral},
  native_walk_displacements: [-21, 21], distinct_holder_outgoing_flux: {lower: negativeWords, upper: neutralWords},
  pointer_order: ["positive", "negative"], probability_denominator: 324, signed_bond_numerators: pointer,
};
const out = new URL("readings.json", import.meta.url);
if (action === "--write") writeFileSync(out, JSON.stringify(output, null, 2) + "\n");
else assert.deepEqual(output, json("readings.json"));
console.log("Verified matched terminal tags on the charged and neutral sources and the complete signed pointer law.");
