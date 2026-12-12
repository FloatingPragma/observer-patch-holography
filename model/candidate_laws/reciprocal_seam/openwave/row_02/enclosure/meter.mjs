// Independent checked field and exchange replay on the two enclosures.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2], 'docs/LSS');
function checked(file, digest) {
  const data = readFileSync(resolve(base,file));
  assert.equal(createHash('sha256').update(data).digest('hex'), digest, file);
  return data;
}
const wasm = checked('engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField,rational:R,showFraction:show} =
  await import(pathToFileURL(resolve(base,'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const read = JSON.parse(readFileSync(0,'utf8'));
const output = read.map(({links,faces,labels,arms,offcut}) => {
  const field = new ElectricField(links, faces, links.map(([x,y,e])=>[x,y,R(...e.split('/'))]));
  const stocks = new Map(Object.entries(labels).map(([x,y])=>[BigInt(x),y]));
  const check = () => {
    for(const [x,k] of stocks) assert.deepEqual(field.enclosed([x]),R([0,1,1,1,0,-3,-3][k]));
  };
  check();
  for(const [x,y] of arms){
    const r=field.compare(kernel,'exchange',stocks,x,y,0);
    assert.equal(r.term.changeThirds,1);
    assert.equal(r.term.amplitudeHalves,2);
  }
  check();
  field.step();
  check();
  return {magnetic:[...field.faces.values()].map(f=>show(f.magnetic)),
          outside:offcut.map(([x,y])=>show(field.read(x,y)))};
});
console.log(JSON.stringify(output));
