// Check the three experiments against the Collider's compiled exchange columns.
// Enumerate label histories, including the two terms of an equal-label gate.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

assert.ok(process.argv[2], 'node transfer.mjs PATH_TO_LDC');
const local = name => resolve(process.argv[2], 'docs/LSS', name);
const {nativeRegion,settle} = await import(pathToFileURL(local('native-settlement.js')));
const bytes = readFileSync(local('engine/lss.wasm'));
assert.equal(createHash('sha256').update(bytes).digest('hex'),
  '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance:{exports:k}} = await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(),1);
const load = name => JSON.parse(readFileSync(new URL(name,import.meta.url)));
const doc = load('transfer.json'), relay = load('relay.json');
const region = nativeRegion({level:doc.level,seed:doc.seed});
const settled = settle(region);
assert.equal(settled.strict,doc.strict);
const rank = (a,b) => {
  const i = region.peers.slice(3*a,3*a+3).indexOf(b);
  assert.ok(i>=0 && settled.words[3*a+i]>>4!==3);
  return settled.ranks[3*a+i];
};
for(const {sites,ranks} of [...doc.selections,...relay.cases]){
  for(const [i,[a,b]] of doc.edges.entries()){
    assert.equal(rank(sites[a],sites[b]),ranks[i]);
    assert.equal(rank(sites[b],sites[a]),ranks[i]);
  }
}

const add = ([a,b],[c,d]) => [a+c,b+d];
const mul = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];
const phase = a => [Math.cos(a),Math.sin(a)];
const prob = ([a,b]) => a*a+b*b;
const check = (p,z) => assert.ok(Math.abs(p-z/doc.unit)<2e-12);
const g = Math.PI/4;
function visit(states,edges) {
  // Disjoint exchanges change only their own link. Every idle link pays once.
  let paths = states.map(({word,f,z})=>{
    const idle = f.reduce((s,x,j)=>s+(edges.includes(j)?0:x*x),0);
    return {word,f,z:mul(z,phase(-idle/108))};
  });
  for(const j of edges){
    const [a,b]=doc.edges[j];
    const out=[];
    for(const {word,f,z} of paths){
      const x=word[a], y=word[b];
      assert.equal(k.electric_term_count(1,x,y),1);
      const col=Array.from({length:6},(_,i)=>k.electric_term_value(1,x,y,0,i));
      const q=col[5];
      assert.deepEqual(col,[y,x,2,-1,0,k.electric_charge_thirds(y)-k.electric_charge_thirds(x)]);
      const before=f[j]**2/108, after=(f[j]+q)**2/108;
      const d=(after-before)/2, w=Math.hypot(g,d), s=Math.sin(w)/w;
      const common=mul(z,phase(-g-(before+after)/2));
      out.push({word,f,z:mul(common,[Math.cos(w),d*s])});
      const swap=word.slice(), moved=f.slice();
      swap[a]=y; swap[b]=x; moved[j]+=q;
      out.push({word:swap,f:moved,z:mul(common,[0,g*s])});
    }
    paths=out;
  }
  return paths;
}

function checkTrial(panel,tag){
  const ready=Array(6).fill(0), calendar=[];
  const ids=doc.edges.map((_,j)=>j).sort((a,b)=>panel.ranks[a]-panel.ranks[b]);
  for(const j of ids){
    const [a,b]=doc.edges[j], n=Math.max(ready[a],ready[b]);
    (calendar[n]??=[]).push(j);
    ready[a]=ready[b]=n+1;
  }
  const stop=panel.arrival??6, coeff=panel.faces[panel.sensor??62];
  const arrival = w=>w[1]===5 && w[2]===0 && w[3]===0;
  let terms=[{word:[5,...tag,0,0],f:doc.initial,z:[1,0]}];
  for(let n=0;n<stop;n++){
    assert.ok(!terms.some(t=>arrival(t.word)));
    terms=visit(terms,calendar[n%calendar.length]);
    if(n+1===calendar.length){
      for(const t of terms)t.k=t.f.reduce((sum,v,j)=>sum+v*coeff[j],0);
      // Keep the midway reading on each history as an analytical index.
      const byReading=new Map();
      for(const t of terms){
        if(!byReading.has(t.k))byReading.set(t.k,[]);
        byReading.get(t.k).push(t);
      }
      terms=[];
      for(const [sensor,group] of byReading){
        let paths=group;
        for(let j=n+1;j<stop;j++){
          assert.ok(!paths.some(t=>arrival(t.word)));
          paths=visit(paths,calendar[j%calendar.length]);
        }
        terms.push(...paths.filter(t=>arrival(t.word)).map(t=>({...t,sensor})));
      }
      break;
    }
  }
  const answers=panel.answers?.map(t=>t.value)??[-6,6];
  const measured=[];
  for(let m=0;m<(panel.arrival?8:5);m++){
    const total=new Map();
    for(const {word,f,z,sensor} of terms){
      assert.deepEqual(f,[0,-1,1,0,-1]);
      assert.ok(answers.includes(sensor));
      const key=word.join('');
      const angle=panel.arrival ? (sensor===answers[1]?Math.PI*m/4:0) : sensor*Math.PI*m/24;
      total.set(key,add(total.get(key)??[0,0],mul(z,phase(angle))));
    }
    measured.push(Array.from(total.values(),prob).reduce((a,b)=>a+b,0));
  }
  for(const [i,p] of measured.entries()){
    if(!panel.arrival)check(p,doc.pulse[i]);
    else check(p,panel.phases[i][tag[0]===tag[1]?1:0]);
  }
}

for(const tag of [[1,2,3],[1,1,1]]){
  checkTrial(doc.selections[0],tag);
  for(const panel of relay.cases)checkTrial(panel,tag);
}
console.log('Collider ranks, exchange writes, earliest stops and all 42 phase rates agree.');
