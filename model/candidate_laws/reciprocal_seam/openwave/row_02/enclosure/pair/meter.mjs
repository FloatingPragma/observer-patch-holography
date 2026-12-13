// Read each parked exchange prefix. Only its independent field copy takes a free step.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2], 'docs/LSS');
function checked(file, digest) {
  const bytes = readFileSync(resolve(base, file));
  assert.equal(createHash('sha256').update(bytes).digest('hex'), digest, file);
  return bytes;
}
const wasm = checked('engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField,rational:R,showFraction:show} =
  await import(pathToFileURL(resolve(base,'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;

const {sites,edges,face,initial,stocks,order} = JSON.parse(readFileSync(0,'utf8'));
assert.equal(sites.length,10);
assert.equal(new Set(sites).size,10);
assert.equal(stocks.length,sites.length);
assert.equal(initial.length,edges.length);
assert.deepEqual(face,sites.slice(0,6));
assert.deepEqual(edges,[
  ...face.map((x,j)=>[x,face[(j+1)%6]]),
  ...[[0,6],[6,7],[2,8],[3,9]].map(([i,j])=>[sites[i],sites[j]])
]);
const bank = new Map(sites.map((x,j)=>[BigInt(x),stocks[j]]));
const parked = new ElectricField(edges,[face],edges.map(([x,y],j)=>[x,y,R(...initial[j].split('/'))]));
function check(field) {
  for (const [x,k] of bank)
    assert.deepEqual(field.enclosed([x]),R(kernel.electric_charge_thirds(k)));
}
function readPrefix() {
  check(parked);
  const values = edges.map(([x,y])=>[x,y,parked.read(x,y)]);
  const copy = new ElectricField(edges,[face],values);
  copy.step();
  check(copy);
  const [ring] = copy.faces.values();
  return {links:values.map(([,,v])=>show(v)), B:show(ring.magnetic),
          stocks:sites.map(x=>bank.get(BigInt(x)))};
}
const output = [readPrefix()];
for (const k of order) {
  const [x,y] = edges[k];
  const {term,peer,outward} = parked.compare(kernel,'exchange',bank,x,y,0);
  assert.equal(term.amplitudeHalves,2);
  assert.deepEqual(peer,R(-outward.n,outward.d));
  output.push(readPrefix());
}
if(process.argv[3]==='waits'){
  const records=[];
  for(let n=0;n<=3;n++){
    check(parked);
    records.push(edges.map(([x,y])=>show(parked.read(x,y))));
    parked.step();
  }
  output.at(-1).waits=records;
}
console.log(JSON.stringify(output));
