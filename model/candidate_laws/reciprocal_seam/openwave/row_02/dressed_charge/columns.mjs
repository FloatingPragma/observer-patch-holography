// Sharp Collider columns before coherent release. Fluxes are oriented thirds.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const root = resolve(process.argv[2], "docs/LSS");
const binary = readFileSync(resolve(root, "engine/lss.wasm"));
const file = resolve(root, "electric-field.js");
const digest = value => createHash("sha256").update(value).digest("hex");
const wasm = digest(binary);
const reader = digest(readFileSync(file, "utf8").replaceAll("\r\n", "\n"));
assert.equal(wasm, "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(reader, "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField, materialTerms, rational} = await import(pathToFileURL(file).href);
const {edges, active} = JSON.parse(readFileSync(0, "utf8"));
const stocks = new Map(active.map(a => [BigInt(a), 0]));
const field = new ElectricField(edges);
let tested = 0;
for (const [a,b] of edges) {
  if (!stocks.has(BigInt(a)) || !stocks.has(BigInt(b))) continue;
  for (const [source, target] of [[a,b], [b,a]]) {
    for (const label of [4,5]) {
      stocks.set(BigInt(source), label);
      const step = field.compare(kernel, "exchange", stocks, source, target, 0);
      assert.deepEqual(step.outward, rational(label === 5 ? 3 : 0));
      assert.deepEqual(step.peer, rational(-step.outward.n));
      assert.equal(step.term.amplitudeHalves, 2);
      const back = field.compare(kernel, "exchange", stocks, target, source, 0);
      assert.deepEqual(back.outward, rational(0));
      assert.deepEqual([stocks.get(BigInt(source)), stocks.get(BigInt(target))], [label,0]);
      stocks.set(BigInt(source), 0);
      tested++;
    }
  }
}
const repair = materialTerms(kernel, "repair", 6, 0).map(t =>
  [t.left, t.right, t.amplitudeHalves, t.coin, t.collar, t.changeThirds]);
console.log(JSON.stringify({wasm, reader, tested, repair}));
