// Sharp controls only. No coherent clock or extra energy table is installed.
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

const result = JSON.parse(readFileSync(0,'utf8')).map(({edges,faces,initial,word,steps}) => {
  const labels = new Map(word.map((x,i)=>[BigInt(i),x]));
  const field = new ElectricField(edges,faces,edges.map(([x,y],i)=>[x,y,R(...initial[i].split('/'))]));
  function check() {
    for(const [i,x] of labels) assert.deepEqual(field.enclosed([i]),R(kernel.electric_charge_thirds(x)));
  }
  check();
  for(const [x,y] of steps){
    const {term,peer,outward}=field.compare(kernel,'exchange',labels,x,y,0);
    assert.equal(term.amplitudeHalves,2);
    assert.deepEqual(peer,R(-outward.n,outward.d));
    check();
  }
  const waits=[];
  for(let t=0;t<4;t++){
    check();
    waits.push(edges.map(([x,y])=>show(field.read(x,y))));
    field.step();
  }
  return {labels:[...labels.values()],waits};
});
console.log(JSON.stringify(result));
