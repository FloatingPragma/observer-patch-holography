// The camera identifies the service. Re-run all branches on fresh sharp openings.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const root = resolve(process.argv[2], 'docs/LSS');
const hashes = {};
function read(name, expected) {
  const bytes = readFileSync(resolve(root, name));
  hashes[name] = createHash('sha256').update(bytes).digest('hex');
  assert.equal(hashes[name], expected);
  return bytes;
}
read('electric-field.js', '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
read('player-camera.js', 'a8060c8d769c77347ae970beb831fd705f8123bbfc2c7b6fb6a66c50ce64cc9a');
const {ElectricField, materialTerms} = await import(pathToFileURL(resolve(root,'electric-field.js')));
const {decodeCamera} = await import(pathToFileURL(resolve(root,'player-camera.js')));
const wasm = read('engine/lss.wasm', '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const camera = decodeCamera(JSON.parse(read('data/player-electric/row9.json',
  'c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be')));
assert.equal(camera.run, 'level202-r3000');
assert.equal(camera.release, '20261203-electric-seams-v1');

const A=1569405423, B=1569405422, C=1569405421;
const byId = new Map(camera.cells.map(c => [c.offset, c]));
function gate(b, rank, receipts) {
  const x = byId.get(A), y = byId.get(b);
  const i = x.neighbors.findIndex(r => r.offset === b);
  const j = y.neighbors.findIndex(r => r.offset === A);
  assert.ok(i>=0 && j>=0);
  const a0=x.neighbors[i], b0=y.neighbors[j];
  assert.deepEqual([a0.service_rank, b0.service_rank],[rank,rank]);
  assert.deepEqual([a0.service_receipt,b0.service_receipt],receipts);
  assert.ok(x.electric[i] === -y.electric[j]);
  return {edge:[A,b], rank, receipts, slots:[i,j], ports:[x.mouths[i],y.mouths[j]]};
}
const gates=[gate(B,8,[18,24]),gate(C,30,[1,4])];
const strict = materialTerms(kernel,'repair',6,0);
assert.equal(strict.length,4);
const trials = strict.map((expected,branch) => {
  const links = new ElectricField([[A,B],[A,C]]);
  const stocks = new Map([[BigInt(A),6],[BigInt(B),0],[BigInt(C),0]]);
  function step(peer,op,index=0) {
    const {term,outward,peer:other} = links.compare(kernel,op,stocks,A,peer,index);
    assert.ok(outward.d===1n && other.d===1n && outward.n===-other.n);
    return term;
  }
  const birth = step(B,'repair',branch);
  assert.deepEqual(birth,expected);
  const quiet = step(C,'repair');
  assert.deepEqual([quiet.left,quiet.right,quiet.changeThirds,quiet.amplitudeHalves],[birth.left,0,0,2]);
  const away = step(C,'exchange'), back = step(C,'exchange');
  assert.deepEqual([away.left,away.right,away.amplitudeHalves],[0,birth.left,2]);
  assert.deepEqual([back.left,back.right,back.amplitudeHalves],[birth.left,0,2]);
  assert.equal(links.read(A,C).n,0n);
  return {birth, quiet, away, back};
});
console.log(JSON.stringify({hashes,release:camera.release,run:camera.run,gates,trials}));
