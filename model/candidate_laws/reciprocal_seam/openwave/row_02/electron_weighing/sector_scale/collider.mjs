// Verify the source heralds, the seven staging transfers, and both sharp pointer limbs.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {colliderRevision} from "../collider-revision.mjs";

const [checkout] = process.argv.slice(2);
assert.ok(checkout, "Pass the pinned Large Defect Collider checkout");
colliderRevision(checkout);
const normalized = path => readFileSync(path, "utf8").replaceAll("\r\n", "\n");
const digest = data => createHash("sha256").update(data).digest("hex");
const local = path => new URL(path, import.meta.url);
const receipt = JSON.parse(normalized(local("readings.json")));
function pinned(path, expected) {
  const raw = normalized(local(path));
  assert.equal(digest(raw), expected);
  return JSON.parse(raw);
}
const camera = pinned("../../../row_04/phase-aperture.json", receipt.camera_sha256);
const dressing = pinned("../../../row_04/released-phase.json", receipt.rank49_dressing_sha256);
assert.equal(camera.manifest_sha256, receipt.manifest_sha256);
const engine = resolve(checkout, "docs/LSS/engine/lss.wasm");
const reader = resolve(checkout, "docs/LSS/electric-field.js");
const binary = readFileSync(engine);
assert.equal(digest(binary), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(digest(normalized(reader)), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField, materialTerms, rational, showFraction} = await import(pathToFileURL(reader));
const fraction = text => rational(...String(text).split("/").map(BigInt));
const edges = camera.gateways.filter(gate => gate[2] !== null).map(gate => gate.slice(0, 2));
const [hub, target, neighbor, other] = receipt.owners_hub_target_spectator_other;

function run(name, spectator) {
  const record = receipt.panels[name];
  const stocks = new Map(camera.sites.map(([owner]) => [BigInt(owner), 0]));
  const initial = dressing.edges.map(([a, b], i) => [a, b, fraction(dressing.initial_gradient[i])]);
  const field = new ElectricField(edges, [], initial);
  // The added source has three positive references and four nonzero seams.
  for (const [a, b, delta] of [[1557806500,1557806872,1], [1557806872,1557806875,1],
                               [1557806874,1557806875,2], [1557806874,1557806877,-1]]) {
    const old = field.read(a, b);
    field.write(a, b, rational(old.n + BigInt(delta) * old.d, old.d));
  }
  const references = [1557806874, 1557806500, 1557806877];
  assert.deepEqual(references, record.additional_colour_references);
  for (const p of [...dressing.initial_colour_references, ...references]) stocks.set(BigInt(p), 1);
  for (const [a,b] of receipt.sources) stocks.set(BigInt(b), 6);
  function compare(a, b, operation, branch) {
    const step = field.compare(kernel, operation, stocks, a, b, branch);
    assert.deepEqual(step.peer, rational(-step.outward.n, step.outward.d));
    for (const p of [a,b]) {
      assert.deepEqual(field.enclosed([p]), rational(kernel.electric_charge_thirds(stocks.get(BigInt(p)))));
    }
    return step;
  }
  const terms = materialTerms(kernel, "repair", 0, 6);
  for (const [i, port] of [5, spectator].entries()) {
    const [a,b] = receipt.sources[i];
    const [,, rank, left, right, current] = camera.gateways.find(gate => gate[0] === a && gate[1] === b);
    assert.deepEqual([left,right,current], [24,18,-3]);
    const matches = terms.filter(term => term.left === port);
    assert.equal(matches.reduce((sum, term) => sum + term.amplitudeHalves ** 2, 0), 2);
    assert.equal(new Set(matches.map(term => [term.right, term.changeThirds].join(","))).size, 1);
    const step = compare(a,b,"repair",terms.indexOf(matches[0]));
    assert.deepEqual(step.before, [0,6]);
    assert.deepEqual([rank, step.term.left, step.term.right, String(step.term.changeThirds)],
                     record.births_rank_left_right_current[i]);
    const f = step.outward, g = step.prior;
    const work = rational(f.n**2n * g.d**2n - g.n**2n * f.d**2n, 18n * f.d**2n * g.d**2n);
    assert.equal(showFraction(work), record.birth_electric_work_in_guide_units[i]);
  }
  const route = receipt.spectator_route;
  for (const [i, from] of route.slice(0, -1).entries()) {
    assert.deepEqual(compare(from, route[i + 1], "exchange", 0).before, [spectator, 0]);
  }
  for (const p of [hub, other]) {
    assert.equal(stocks.get(BigInt(p)), 0);
    stocks.set(BigInt(p), 4);
  }
  const read = () => [target, neighbor, other].map(p => showFraction(field.read(hub, p)));
  assert.deepEqual([hub, target, neighbor, other].map(p => stocks.get(BigInt(p))), [4,5,spectator,4]);
  assert.deepEqual(read(), record.hub_flux_thirds_before);
  assert.deepEqual(compare(hub, target, "exchange", 0).before, [4,5]);
  assert.deepEqual(read(), record.hub_flux_thirds_after);
}

run("one_lower", 4);
run("two_lowers", 5);
console.log("Collider agrees on both heralds, staging routes and electric hop readings.");
