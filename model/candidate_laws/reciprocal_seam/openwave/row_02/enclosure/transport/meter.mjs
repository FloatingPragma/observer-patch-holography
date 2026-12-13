// Check signed exchange and field traces against the compiled Collider.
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
const {sites,edges,initial,stocks,programs} = JSON.parse(readFileSync(0,'utf8'));
const output = programs.map(program=>{
  const bank=new Map(sites.map((x,i)=>[BigInt(x),stocks[i]]));
  const field=new ElectricField(edges,[sites.slice(0,6)],edges.map(([x,y],j)=>[x,y,R(initial[j])]));
  const record=()=>{
    const [face]=field.faces.values();
    for(const [x,k] of bank)assert.deepEqual(field.enclosed([x]),R(kernel.electric_charge_thirds(k)));
    return {links:edges.map(([x,y])=>show(field.read(x,y))),B:show(face.magnetic),
            lower:sites.find(x=>bank.get(BigInt(x))===5)};
  };
  const trace=[record()];
  for(const i of program) {
    if(i===-1)field.step();
    else{
      const [x,y]=edges[i];
      const {term,peer,outward}=field.compare(kernel,'exchange',bank,x,y,0);
      assert.equal(term.amplitudeHalves,2);
      assert.deepEqual(peer,R(-outward.n,outward.d));
    }
    trace.push(record());
  }
  return trace;
});
console.log(JSON.stringify(output));
