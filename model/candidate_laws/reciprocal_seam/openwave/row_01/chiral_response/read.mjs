// Reuse the authenticated complete chart from the paired-arm experiment.
// Its native.mjs --archive ... checks the source, including both mouth records.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync,writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {fileURLToPath,pathToFileURL} from "node:url";
import {parseArgs} from "node:util";

const {values} = parseArgs({options:{ldc:{type:"string"},write:{type:"boolean"}}});
const local = name => fileURLToPath(new URL(name, import.meta.url));
const source = readFileSync(local("../contrast_routing/source.json"));
const {release,run,inputs,edges,owners,service} = JSON.parse(source);
const hash = bytes => createHash("sha256").update(bytes).digest("hex");
const root = resolve(values.ldc ?? local("../../../../../../../large-defect-collider"),"docs/LSS");
function checked(file){
  const bytes = readFileSync(resolve(root,file));
  assert.equal(hash(bytes),inputs[file]);
  return bytes;
}
checked("electric-field.js");
const {ElectricField,rational,materialTerms} = await import(pathToFileURL(resolve(root,"electric-field.js")));
const kernel = (await WebAssembly.instantiate(checked("engine/lss.wasm"))).instance.exports;
assert.deepEqual(service.map(e=>[e.owner,e.peer,e.rank,e.receipt]),[[10,11,32,18],[11,10,32,24]]);
const ids = Array.from({length:owners},(_,k)=>k);
const directed = edges.flatMap(([i,j])=>[[i,j],[j,i]]).sort(([i,j],[x,y])=>i-x||j-y);
const gates = [];
for(const fixed of [10,11,null,null,null]){
  const gate = directed.find(([a,b])=>(fixed===null||a===fixed) &&
    !gates.flat().includes(a)&&!gates.flat().includes(b)&&b!==11);
  assert.ok(gate);
  gates.push(gate);
}
const senders=gates.map(([a])=>a), receivers=gates.map(([,b])=>b);
// Route each compensator along the breadth-first tree rooted at the parent.
const parent = new Map([[10,null]]);
for(const [i] of parent)for(const [a,b] of directed)if(a===i&&!parent.has(b))parent.set(b,i);
const opening = new ElectricField(edges);
function raw(r){ assert.equal(r.d,1n); return Number(r.n); }
for(let k=2;k<5;k++){
  let a=senders[k];
  while(a!==10){
    const b=parent.get(a);
    assert.ok(Number.isInteger(b));
    opening.write(a,b,rational(1+raw(opening.read(a,b))));
    a=b;
  }
}
const initial = edges.map(([a,b])=>[a,b,raw(opening.read(a,b))]).filter(([, ,r])=>r);
const inventory = new Map(ids.map(i=>[BigInt(i),i===10?6:Math.max(0,senders.indexOf(i)-1)]));
for(const i of ids)assert.equal(raw(opening.enclosed([i])),i===10?-3:senders.slice(2).includes(i)?1:0);

function observe(branch,mask){
  const stocks = new Map(inventory);
  const field = new ElectricField(edges,[],initial.map(([a,b,k])=>[a,b,rational(k)]));
  function compare(a,b,op="exchange",k=0){
    const prior=raw(field.read(b,a));
    const {term,outward,peer,before} = field.compare(kernel,op,stocks,a,b,k);
    assert.equal(raw(outward)+raw(peer),0);
    if(op==="exchange")assert.deepEqual([term.left,term.right,term.amplitudeHalves],[before[1],before[0],2]);
    return {term,delta:raw(peer)-prior};
  }
  const birth = branch===null?null:compare(10,11,"repair",branch).term;
  const start = new Map(stocks), links = new Map(field.seams);
  const selected = gates.filter((_,k)=>mask&(1<<k));
  const prior=raw(field.enclosed(receivers));
  const sum = selected.reduce((t,[a,b])=>t+compare(a,b).delta,0);
  assert.equal(raw(field.enclosed(receivers))-prior,sum);
  const back = selected.reverse().reduce((t,[a,b])=>t+compare(a,b).delta,0);
  assert.equal(sum+back,0);
  assert.deepEqual(field.seams,links);
  assert.deepEqual(stocks,start);
  return {birth,sum};
}
const parentRead=observe(null,1).sum;
const branches=materialTerms(kernel,"repair",6,0).map((birth,k)=>{
  const sums=Array.from({length:32},(_,mask)=>{
    const reading=observe(k,mask);
    assert.deepEqual(reading.birth,birth);
    return reading.sum;
  });
  return {birth,sums};
});
assert.equal(branches.length,4);
const record={release,run,chartSHA256:hash(source),inputs,gates,initial,parentRead,branches};
const out=local("readings.json");
if(values.write)writeFileSync(out,JSON.stringify(record,null,2)+"\n");
else assert.deepEqual(record,JSON.parse(readFileSync(out)));
console.log({gates,parentRead,words:1+32*branches.length,chartSHA256:record.chartSHA256});
