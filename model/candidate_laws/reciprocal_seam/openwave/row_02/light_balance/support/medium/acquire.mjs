// Replay the sharp labels and writes. The vacuum projection is calculated separately.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2], 'docs/LSS');
function checked(file,hash) {
  const data = readFileSync(resolve(base,file));
  assert.equal(createHash('sha256').update(data).digest('hex'),hash,file);
  return data;
}
const wasm = checked('engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField,rational,showFraction,materialTerms} =
  await import(pathToFileURL(resolve(base,'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {A,H,B,faces,links,labels,paths} = JSON.parse(readFileSync(0,'utf8'));
const initial = links.map(([x,y,f])=>[x,y,rational(...f.split('/'))]);
const fields = f => links.map(([x,y])=>showFraction(f.read(x,y)));
const seed = new Map(Object.entries(labels).map(([x,s])=>[BigInt(x),s]));
assert.deepEqual([A,H,B].map(x=>seed.get(BigInt(x))),[6,0,0]);

function quiet(stocks) {
  for (const [x,y] of links) {
    const a=stocks.get(BigInt(x)), b=stocks.get(BigInt(y));
    const terms=materialTerms(kernel,'repair',a,b);
    assert.equal(terms.length,1);
    const [t]=terms;
    assert.deepEqual([t.left,t.right,t.changeThirds,t.amplitudeHalves],[a,b,0,2]);
  }
}

function opening(receiver) {
  return materialTerms(kernel,'repair',6,0).map((term,j)=>{
    const stocks = new Map(seed), field = new ElectricField(links,faces,initial);
    const hit=field.compare(kernel,'repair',stocks,A,receiver,j);
    assert.deepEqual(hit.term,term);
    quiet(stocks);
    return {term, field:fields(field)};
  });
}

// The cold copy has already passed the lower-at-H and radiation-vacuum tests.
// Read changes relative to its stationary opening. Each word is an involution.
const deliveries=paths.map(path=>{
  const stocks=new Map(seed), field=new ElectricField(links,faces);
  stocks.set(BigInt(A),4);
  stocks.set(BigInt(H),5);
  quiet(stocks);
  const cold=new Map(stocks);
  const exchange=([x,y])=>field.compare(kernel,'exchange',stocks,x,y,0).term.changeThirds;
  const shifts=path.map(exchange);
  const end=new Map(cold);
  end.set(BigInt(H),4);
  end.set(BigInt(path[Math.floor(path.length/2)][1]),5);
  assert.deepEqual(stocks,end);
  quiet(stocks);
  const kick=fields(field);
  path.toReversed().forEach(exchange);
  assert.deepEqual(stocks,cold);
  assert.ok(fields(field).every(x=>x==='0'));
  return {shifts,kick};
});
console.log(JSON.stringify({opening:opening(H),other_first:opening(B),deliveries}));
