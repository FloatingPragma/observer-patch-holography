// Exact two-arm experiment on the closed aperture using the Collider kernel.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { pathToFileURL } from 'node:url';
import { resolve } from 'node:path';
const root = resolve(process.argv[2],'docs/LSS');
const hash = x => createHash('sha256').update(x).digest('hex');
const kernel = readFileSync(resolve(root,'engine/lss.wasm'));
const file = resolve(root,'electric-field.js');
const {edges,faces,cases,collider} = JSON.parse(readFileSync(new URL('records.json',import.meta.url)));
assert.equal(hash(kernel),'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(hash(readFileSync(file)),collider);
const api = (await WebAssembly.instantiate(kernel)).instance.exports;
const {ElectricField,rational,materialTerms} = await import(pathToFileURL(file));
const charge = i => api.electric_charge_thirds(i);
for (let i=0;i<7;++i) for (let j=0;j<7;++j) {
  const [t] = materialTerms(api,'exchange',i,j);
  assert.deepEqual([t.left,t.right,t.changeThirds],[j,i,charge(j)-charge(i)]);
}
function start() {
  // Arbitrary common spectator labels. Only the two changed contacts matter.
  const stocks = new Map([...new Set(edges.flat())].map((a,i)=>[BigInt(a),i%7]));
  for(const c of cases) edges[c.source].forEach((a,i)=>stocks.set(BigInt(a),i?4:5));
  const field = new ElectricField(edges,faces);
  const write = route => {
    for(const e of route) field.compare(api,'exchange',stocks,...edges[e],0);
  };
  const read = e => {
    const [a,b]=edges[e], l=field.read(a,b), r=field.read(b,a);
    assert.equal(l.n*r.d,-r.n*l.d);
    return l;
  };
  return {stocks,field,read,write};
}
const circuits = cases.map(({route})=>{
  const {stocks,field,read,write}=start(), initial=new Map(stocks);
  write(route);
  assert.deepEqual(stocks,initial);
  const j=edges.map((_,i)=>Number(read(i).n));
  field.step();
  const mid=edges.map((_,i)=>read(i));
  write(route.slice().reverse());
  assert.deepEqual(stocks,initial);
  mid.forEach(({n,d},i)=>assert.deepEqual(read(i),rational(n-d*BigInt(j[i]),d)));
  return j.map((v,i)=>[i,v]).filter(([,v])=>v);
});
const route=[21,19,11], runs=[];
for (const [length,lag] of [[0,0],[1,0],[2,0],[3,0],[3,6],[3,12],[3,15]]) {
  const a=start(),b=start(), records=[];
  for(let n=0;n<=60;++n){
    if(n===lag){
      a.write([14]);
      for(const arm of [a,b])arm.write(route.slice(0,length));
    }
    records.push(cases.map(({listener})=>{
      const x=a.read(listener), y=b.read(listener);
      const {n,d}=rational(x.n*y.d-y.n*x.d,x.d*y.d);
      return n===0n?'0':n+'/'+d;
    }));
    for(const arm of [a,b])arm.field.step();
  }
  // Preserve both listeners at lag zero. A translated trace needs only its exact match.
  if(lag)assert.deepEqual(records,[...Array(lag).fill(['0','0']),...runs[3].records.slice(0,-lag)]);
  runs.push({length,lag,...(lag?{shifted:true}:{records})});
}
process.stdout.write(JSON.stringify({wasm:hash(kernel),circuits,route,runs}));
