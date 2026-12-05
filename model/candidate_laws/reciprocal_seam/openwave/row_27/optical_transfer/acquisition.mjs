// Native signed electric comparisons after the six-owner primary booking.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const job = JSON.parse(readFileSync(0, "utf8"));
const { archive, replay } = job.survey;
const { edges, faces, owners, installations, instrument_faces, birth_pairs } = archive;
const file = (name) => resolve(process.argv[2], "docs", "LSS", name);
const hash = (data) => createHash("sha256").update(data).digest("hex");
const binary = readFileSync(file("engine/lss.wasm"));
const reader = readFileSync(file("electric-field.js"), "utf8").replaceAll("\r\n", "\n");
const wasm_sha256 = hash(binary);
const reader_sha256 = hash(reader);
assert.equal(wasm_sha256, "a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0");
assert.equal(reader_sha256, "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const { ElectricField, materialTerms, rational, showFraction } =
  await import(pathToFileURL(file("electric-field.js")).href);
const step = rational(1, 3);
const changedStep = rational(1, 2);
const endpoints = [...new Set(edges.flat())];
const taps = installations.map((installation) => installation[2]);
const subtract = (a, b) => rational(a.n*b.d - b.n*a.d, a.d*b.d);
const encode = (table) => table.map((row) => row.map(showFraction));
const differences = (marked, sham) =>
  marked.map((row, i) => row.map((v, j) => subtract(v, sham[i][j])));
const birthIndex = birth_pairs.map(([a, b]) => edges.findIndex(([u, v]) => u === a && v === b));
const initial = [...archive.archived_field];
assert.deepEqual(birthIndex.map((i) => initial[i]), [3, 0]);
for (const i of birthIndex) initial[i] = 0;
const reference = edges.map(([a, b], i) => [a, b, rational(initial[i])]);
const relayFace = faces.findIndex((f) => f.includes(birth_pairs[0][1]));
assert.equal(relayFace, instrument_faces[4]);
assert(!faces.some((f) => birth_pairs[0].every((v) => f.includes(v))));

function openingStocks(fine) {
  const stocks = new Map(endpoints.map((a) => [BigInt(a), 4]));
  owners.forEach((a, i) => stocks.set(BigInt(a), fine[i]));
  for (const [station, reserve] of installations) {
    assert(!owners.includes(station) && !owners.includes(reserve));
    stocks.set(BigInt(station), 4);
    stocks.set(BigInt(reserve), 5);
  }
  return stocks;
}

// Return every stock to its owner. Only a closed winding of flux remains.
function wind(field, stocks, face, station, reserve, sign) {
  if (sign === 0) return;
  const before = new Map(stocks);
  const local = face.indexOf(station);
  assert(local >= 0 && !face.includes(reserve));
  const ring = [...face.slice(local), ...face.slice(0, local)];
  if (sign < 0) ring.splice(1, ring.length - 1, ...ring.slice(1).reverse());
  const tour = ring.map((a, i) => [a, ring[(i + 1) % ring.length]]);
  function exchange(a, b) {
    const { term } = field.compare(kernel, "exchange", stocks, a, b, 0);
    assert.equal(term.amplitudeHalves, 2);
  }
  for (const [a, b] of tour) exchange(a, b);
  exchange(station, reserve);
  for (const [a, b] of [...tour].reverse()) exchange(b, a);
  exchange(station, reserve);
  assert.deepEqual(stocks, before);
}
function launch(field, stocks, j, sign) {
  const [station, reserve] = installations[j];
  wind(field, stocks, faces[instrument_faces[j]], station, reserve, sign);
}

// Count all fine preparations and native coin records. Keep one executable
// branch per post-repair current pair for the free-field propagation sweep.
const representatives = new Map();
const source_counts = { equal: {}, opposite: {} };
let fine_count = 0;
let branch_count = 0;
let relay_exit_checks = 0;
function prepare(field, stocks, branches) {
  const receipts = archive.primary_pairs.map(([a, b], i) => {
    const receipt = field.compare(kernel, "repair", stocks, a, b, branches[i]);
    assert.deepEqual(receipt.peer, rational(-receipt.outward.n, receipt.outward.d));
    return receipt.term;
  });
  return birth_pairs.map(([a, b]) => {
    const i = archive.primary_pairs.findIndex(([u, v]) => u === a && v === b);
    const current = receipts[i].changeThirds / 3;
    assert.equal(showFraction(field.read(a, b)), String(3 * current));
    return { current, collar: receipts[i].collar };
  });
}
function relay(field, stocks) {
  // The receiving birth owner 3351 reads its own copy. A nonzero
  // primary record books one fixed winding. Its two post-repair stocks
  // determine which signed impulse the watching station will receive.
  const [partner, station] = birth_pairs[0];
  const local = field.read(station, partner);
  if (local.n !== 0n) wind(field, stocks, faces[relayFace], station, partner, -1);
}
function collect(fine) {
  fine_count++;
  const before = branch_count;
  const exits = new Set();
  function visit(index, labels, branches) {
    if (index < archive.primary_pairs.length) {
      const [a, b] = archive.primary_pairs[index].map((v) => owners.indexOf(v));
      const terms = materialTerms(kernel, "repair", labels[a], labels[b]);
      for (const [k, term] of terms.entries()) {
        assert.equal(term.amplitudeHalves ** 2 * terms.length, 4);
        const next = [...labels];
        next[a] = term.left;
        next[b] = term.right;
        visit(index + 1, next, [...branches, k]);
      }
      return;
    }
    branch_count++;
    const field = new ElectricField(edges, [], reference);
    const stocks = openingStocks(fine);
    const [left, right] = prepare(field, stocks, branches);
    // Prove that grouping by the two currents preserves every seam input
    // to the free update, including on branches sharing a stock exit.
    const expected = [...initial];
    expected[birthIndex[0]] += 3 * left.current;
    expected[birthIndex[1]] += 3 * right.current;
    const flux = () => edges.map(([a, b]) => showFraction(field.read(a, b)));
    assert.deepEqual(flux(), expected.map(String));
    const key = [left.current, right.current].join(",");
    const counts = source_counts[left.collar === right.collar ? "equal" : "opposite"];
    counts[key] = (counts[key] ?? 0) + 1;
    if (!representatives.has(key)) representatives.set(key, { fine, branches });
    const exit = JSON.stringify([key, labels]);
    if (exits.has(exit)) return;
    exits.add(exit);
    // Other post-repair stocks can lie on a launch tour. Test the positive
    // winding on each exit, then undo it before testing the next installation.
    for (let j = 0; j < installations.length; j++) {
      launch(field, stocks, j, 1);
      assert.deepEqual(flux(), expected.map((v, k) => String(v + replay.native.signatures[j][k])));
      launch(field, stocks, j, -1);
      assert.deepEqual(flux(), expected.map(String));
    }
    const before = edges.map(([a, b]) => field.read(a, b));
    relay(field, stocks);
    const shift = edges.map(([a, b], i) => Number(showFraction(subtract(field.read(a,b), before[i]))));
    assert.deepEqual(shift, replay.native.signatures[4].map((x) => x * left.current || 0));
    relay_exit_checks++;
  }
  visit(0, fine, []);
  assert.equal(branch_count - before, 16);
}
for (const word of archive.primary_openings) {
  let inputs = [[]];
  for (const load of word) {
    const choices = [[0], [1,2,3,4,5], [6]][load];
    inputs = inputs.flatMap((p) => choices.map((v) => [...p, v]));
  }
  inputs.forEach(collect);
}
assert.equal(fine_count, 132);
assert.equal(branch_count, 2112);
assert.equal(relay_exit_checks, 528);
assert.equal(representatives.size, 9);

function read(field) {
  return taps.map(([a,b]) => {
    const value = field.read(a,b);
    assert.deepEqual(field.read(b,a), rational(-value.n, value.d));
    return value;
  });
}
function trace(key, { j, sign = 1, broadcast = false, marks = [], active = faces, h = step, last = job.last } = {}) {
  const { fine, branches } = representatives.get(key);
  const field = new ElectricField(edges, active, reference);
  const stocks = openingStocks(fine);
  prepare(field, stocks, branches);
  if (broadcast) relay(field, stocks);
  if (j !== undefined) launch(field, stocks, j, sign);
  marks.forEach((v, station) => launch(field, stocks, station, v));
  const history = [];
  for (let t = 0; t <= last; t++) {
    history.push(read(field));
    if (t < last) field.step(h);
  }
  return history;
}

const backgrounds = {};
const broadcast_backgrounds = {};
const broadcast_with_marks = {};
const held_marks = [-1, 1, 1, -1, 0];
const signed = [];
const changed_signed = [];
const basisKey = "0,0";
const ordinaryBlank = trace(basisKey);
const changedBlank = trace(basisKey, { h: changedStep });
for (let j = 0; j < taps.length; j++) {
  signed.push(encode(differences(trace(basisKey, { j }), ordinaryBlank)));
  changed_signed.push(encode(differences(trace(basisKey, { j, h: changedStep }), changedBlank)));
}
const sweep = createHash("sha256");
for (const key of [...representatives.keys()].sort()) {
  const blank = trace(key);
  backgrounds[key] = encode(blank);
  broadcast_backgrounds[key] = encode(trace(key, { broadcast: true }));
  broadcast_with_marks[key] = encode(trace(key, { broadcast: true, marks: held_marks }));
  for (let j = 0; j < taps.length; j++) {
    for (const sign of [-1, 1]) {
      const raw = trace(key, { j, sign });
      sweep.update(JSON.stringify([key, j, sign, encode(raw)]));
      const found = differences(raw, blank);
      const oriented = found.map((row) => row.map((v) => rational(v.n * BigInt(sign), v.d)));
      assert.deepEqual(encode(oriented), signed[j]);
    }
  }
}

const shutter_hashes = {};
for (let off = -1; off < faces.length; off++) {
  const options = { active: faces.filter((_, j) => j !== off), last: 12 };
  const blank = trace(basisKey, options);
  const panels = taps.map((_, j) => encode(differences(trace(basisKey, { ...options, j }), blank)));
  shutter_hashes[off < 0 ? "intact" : String(off)] = hash(JSON.stringify(panels));
}
process.stdout.write(JSON.stringify({
  release: job.survey.release,
  manifests: job.survey.manifests,
  ordinary_rows_sha256: archive.ordinary_rows_sha256,
  wasm_sha256, reader_sha256, fine_count, branch_count, relay_exit_checks, source_counts,
  appointments: job.last + 1,
  stations: installations.map(([a]) => a), head_edges: taps,
  source_sweep_sha256: sweep.digest("hex"), shutter_hashes,
  signed, changed_signed, backgrounds, broadcast_backgrounds, held_marks, broadcast_with_marks,
}));
