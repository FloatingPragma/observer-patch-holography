// Acquire the intact strict birth and both possible services at its third observer.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {colliderRevision} from "../collider-revision.mjs";

const [oph, collider] = process.argv.slice(2);
const revision = colliderRevision(collider);
const digest = value => createHash("sha256").update(value).digest("hex");
const normalized = file => readFileSync(file, "utf8").replaceAll("\r\n", "\n");
const law = resolve(oph, "model/candidate_laws/reciprocal_seam");
function load(file, checksum) {
  const raw = normalized(resolve(law, file));
  assert.equal(digest(raw), checksum);
  return JSON.parse(raw);
}
const manifestSHA = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac";
const manifest = load("runs/level202-r7904/manifest.json", manifestSHA);
const dressing = load("openwave/row_04/released-phase.json",
  "1f91014c99e519a78909d19615e88222c003867ac5dbacd30b8c8c380db70b2f");
const wiring = load("openwave/row_30/collective-wiring.json", dressing.wiring_sha256);
const owners = [...dressing.source, dressing.receiver];
assert.deepEqual(owners, [1557806150, 1557806151, 1557806148]);
assert.equal(wiring.manifestSHA256, manifestSHA);
const bonds = [owners.slice(0, 2), owners.slice(1)];
const gates = bonds.map(([a,b]) => wiring.edges.find(e => e.a === Math.min(a,b) && e.b === Math.max(a,b)));
assert.deepEqual(gates.map(g => g.rank), [49, 50]);
const base = resolve(collider, "docs/LSS");
const wasm = readFileSync(resolve(base, "engine/lss.wasm"));
const wasmSHA = "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916";
assert.equal(digest(wasm), wasmSHA);
const fieldFile = resolve(base, "electric-field.js");
assert.equal(digest(normalized(fieldFile)), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const {ElectricField, materialTerms, rational, showFraction} = await import(pathToFileURL(fieldFile));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const parse = x => rational(...String(x).split("/").map(BigInt));
const sites = [...new Set(dressing.edges.flat())];

function prepare() {
  const stocks = new Map(sites.map(s => [BigInt(s), 0]));
  for (const s of dressing.initial_colour_references) stocks.set(BigInt(s), 1);
  stocks.set(BigInt(owners[1]), 6);
  const inputs = dressing.edges.map(([a,b], k) => [a,b,parse(dressing.initial_gradient[k])]);
  return {stocks, field: new ElectricField(dressing.edges, dressing.faces, inputs)};
}
function service(prep, op, bond, index=0) {
  const r = prep.field.compare(kernel, op, prep.stocks, ...bond, index);
  assert.deepEqual(r.peer, rational(-r.outward.n, r.outward.d));
  for (const [site,label] of prep.stocks)
    assert.deepEqual(prep.field.enclosed([site]), rational(kernel.electric_charge_thirds(label)));
  return {after:[r.term.left, r.term.right], signed_halves:r.term.amplitudeHalves,
    flux_before:showFraction(r.prior), flux_after:showFraction(r.outward), collar:r.term.collar,
    coin:r.term.coin};
}
function watch(state) {
  return {stocks:owners.map(a => state.stocks.get(BigInt(a))),
    field:bonds.map(b => showFraction(state.field.read(...b)))};
}
const birth = materialTerms(kernel, "repair", 0, 6).map((_, index) => {
  const state = prepare();
  return service(state, "repair", bonds[0], index);
});
const sideControls = birth.map((_, index) => {
  const state = prepare();
  service(state, "repair", bonds[0], index);
  const separate = () => watch(state).stocks.map(s => Number(s !== 0)).join() === "1,0,1";
  service(state, "repair", bonds[1]);
  const ordinary = separate();
  service(state, "exchange", bonds[1]);
  const transferred = separate();
  service(state, "exchange", bonds[1]);
  const returned = separate();
  assert.deepEqual([ordinary, transferred, returned], [false, true, false]);
  return {birth_branch:index, ordinary, transferred, returned};
});
const walks = [[]], seen = new Map();
for (const route of walks) {
  const state = prepare();
  service(state, "repair", bonds[0]);
  for (const j of route) service(state, "exchange", bonds[j]);
  const word = watch(state), k = word.stocks.join();
  if (seen.has(k)) { assert.deepEqual(seen.get(k).word, word); continue; }
  const row = {word, services:[]};
  seen.set(k, row);
  for (const [j, bond] of bonds.entries()) {
    const quiet = service(state, "repair", bond);
    assert.deepEqual(watch(state), word);
    const swap = service(state, "exchange", bond);
    assert.equal(swap.signed_halves, 2);
    row.services.push({quiet, swap, next:watch(state).stocks});
    service(state, "exchange", bond);
    assert.deepEqual(watch(state), word);
    walks.push([...route, j]);
  }
}
assert.equal(seen.size, 6);
console.log(JSON.stringify({release:manifest.release, run:manifest.run, manifest_sha256:manifestSHA,
  collider_commit:revision, wasm_sha256:wasmSHA,
  owners, ranks:gates.map(g => g.rank), bonds, birth, side_controls:sideControls,
  words:[...seen.values()]}, null, 2));
