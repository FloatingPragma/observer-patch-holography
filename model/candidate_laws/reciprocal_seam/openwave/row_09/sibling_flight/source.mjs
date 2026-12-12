// Enrolled tracks, complete signed source terms and dressed exchanges.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {decodeCamera} from "../../../../../../../large-defect-collider/docs/LSS/player-camera.js";
import {materialTerms} from "../../../../../../../large-defect-collider/docs/LSS/electric-field.js";

const ldc = new URL("../../../../../../../large-defect-collider/docs/LSS/", import.meta.url);
const read = (path, digest) => {
  const bytes = readFileSync(new URL(path, ldc));
  assert.equal(createHash("sha256").update(bytes).digest("hex"), digest);
  return bytes;
};
const wasm = read("engine/lss.wasm", "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const pin = "c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be";
const packet = JSON.parse(read("data/player-electric/row9.json", pin));
const camera = decodeCamera(packet);
assert.equal(camera.run, "level202-r3000");
assert.equal(camera.release, "20261203-electric-seams-v1");
const cells = new Map(camera.cells.map(c => [c.offset,c]));
const rim = [1569405423,1569405421,1569405413,1569405415,1569405414,1569405420];
const balance = [1569405422,1569405410,1569405329,1569405340];
const rows = [...rim,...balance].map(id => {
  const c = cells.get(id);
  return {id, ports:c.mouths, peers:c.neighbors.map(x=>x.offset),
    ranks:c.neighbors.map(x=>x.service_rank), words:c.neighbors.map(x=>x.service_receipt),
    electric:c.electric.slice(0,3), charges:c.electric.slice(5,7)};
});
const kernelTerms = {};
for (const op of ["repair","exchange","withhold"]) {
  kernelTerms[op] = {};
  for (const a of [0,4,5,6]) for (const b of [0,4,5,6]) {
    kernelTerms[op][[a,b]] = materialTerms(kernel, op, a, b);
  }
}
const charges = Array.from({length:7},(_,i)=>kernel.electric_charge_thirds(i));
console.log(JSON.stringify({rim,balance,rows,charges,kernelTerms,camera_sha256:pin}));
