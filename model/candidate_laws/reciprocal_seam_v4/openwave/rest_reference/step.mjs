// Independent replay from the Collider geometry and electric columns.
// The time ordering is registered v4, not the continuous-repair pilot.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const root = process.argv[2];
assert.ok(root,'node step.mjs PATH_TO_LDC');
const local = name => resolve(root,'docs/LSS',name);
const {enrolledSphere} = await import(pathToFileURL(local('native-preparation.js')));
const doc = JSON.parse(readFileSync(new URL('step.json',import.meta.url)));
const bytes = readFileSync(local('engine/lss.wasm'));
assert.equal(createHash('sha256').update(bytes).digest('hex'),
  '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance:{exports:k}} = await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(),1);
const {seed,owners,wiring} = enrolledSphere({level:4,seed:doc.seed});
assert.equal(seed,String(doc.seed));
assert.equal(owners,5120);
const path = doc.holders, n = path.length;
const bonds = path.slice(1).map((v,j)=>[path[j],v]);
const joins = seq => seq.slice(1).map((v,j)=>[seq[j],v]);
const linked = (a,b) => wiring.peers.slice(3*a,3*a+3).includes(b);
for (const [a,b] of [...bonds,...joins(doc.bypass),...doc.fixed])
  assert.ok(linked(a,b) && linked(b,a));
const order = doc.priorities.map((_,i)=>i).sort((a,b)=>doc.priorities[a]-doc.priorities[b]);
const layers = [], ready = Array(n).fill(0);
for (const j of order) {
  const t = Math.max(ready[j],ready[j+1]);
  (layers[t]??=[]).push(j);
  ready[j]=ready[j+1]=t+1;
}
assert.deepEqual(layers,doc.layers);
const charge = x => k.electric_charge_thirds(x);
const col = (a,b) => {
  assert.equal(k.electric_term_count(1,a,b),1);
  return Array.from({length:6},(_,j)=>k.electric_term_value(1,a,b,0,j));
};
assert.deepEqual(col(5,1),[1,5,2,-1,0,4]);
assert.deepEqual(col(1,5),[5,1,2,-1,0,-4]);
assert.deepEqual(col(1,1),[1,1,2,-1,0,0]);
const change = col(5,1)[5], r = doc.cut+1, g = Math.PI/4;
const close = (x,y) => assert.ok(Math.abs(x-y)<2e-11,[x,y].join(' vs '));
function checkInputs(offset) {
  const totals = new Int32Array(owners);
  function add(a,b,c){totals[a]+=c; totals[b]-=c;}
  for (const [a,b,c] of doc.fixed) add(a,b,c);
  for (const [a,b] of joins(doc.bypass)) add(a,b,offset);
  for (const [a,x] of doc.held) totals[a]-=charge(x);
  for (let j=0;j<n;j++) totals[path[j]]-=charge(j===0?5:1);
  for (let j=0;j<n-1;j++) add(...bonds[j],-2+(j===doc.cut?offset:0));
  assert.ok(totals.every(x=>x===0));
  return ((offset-2+change)**2-(offset-2)**2)/108;
}
const weights = [0];
for (let j=1;j<n-1;j++)
  weights.push(weights[j-1]+Math.sign(doc.priorities[j]-doc.priorities[j-1]));
function initial(p) {
  const d = Math.sin(p)/Math.hypot(1,Math.sin(p));
  const v = path.map((_,j)=>{
    const w = Math.abs(j-48)<=32 ?
      Math.exp(-((j-48)**2)/256)*Math.sqrt(1+d*(-1)**j) : 0;
    return [w*Math.cos(p*j),w*Math.sin(p*j)];
  });
  const norm = Math.hypot(...v.flat());
  for (const x of v) {x[0]/=norm; x[1]/=norm;}
  for (let h=2*Math.ceil(Math.max(...weights)/2)-1;h>=Math.min(...weights);h--) {
    for (let j=0;j<n-1;j++) if (weights[j]<=h && (h-weights[j])%2===0) {
      const a=v[j], b=v[j+1], x=a[0]-b[0], y=a[1]-b[1];
      a[0]-=(x+y)/2; a[1]-=(y-x)/2;
      b[0]+=(x+y)/2; b[1]+=(y-x)/2;
    }
  }
  return v;
}
function rotate(x,y,p){return [x*Math.cos(p)+y*Math.sin(p),y*Math.cos(p)-x*Math.sin(p)];}
function advance(v,layer,f,park=false) {
  const out = v.map(([x,y],j)=>rotate(x,y,j<r?0:f));
  for (const j of layer) {
    if (park && j===r-1) continue;
    const l=j<r?0:f, h=j+1<r?0:f;
    const d=(h-l)/2, w=Math.hypot(d,g), c=Math.cos(w), b=Math.sin(w)/w;
    for (const t of [0,1]) {
      const [x,y]=v[j+t], [a,z]=v[j+1-t], a0=t?-d:d;
      out[j+t]=rotate(c*x-b*(a0*y+g*z),c*y+b*(a0*x+g*a),g+(l+h)/2);
    }
  }
  return out;
}
function read(v,record) {
  v.forEach(([x,y],j)=>close(x*x+y*y,record.locations[j]));
  let arm = v;
  for (const expected of record.ports) {
    for (const layer of layers) arm=advance(arm,layer,0,true);
    const ports=[[0,0],[0,0]];
    for (let j=0;j<n;j++) {
      const [x,y]=v[j], [a,b]=arm[j], q=ports[+(j>=r)];
      q[0]+=((x+a)**2+(y+b)**2)/4;
      q[1]+=((x+b)**2+(y-a)**2)/4;
    }
    ports.flat().forEach((x,j)=>close(x,expected.flat()[j]));
  }
}
for (const trial of doc.trials) {
  const f=checkInputs(trial.offset);
  let v=initial(trial.phase), t=0;
  read(v,trial.initial);
  for (const stop of trial.stops) {
    while (t<stop.sweeps) {
      for (const layer of layers) v=advance(v,layer,f);
      t++;
    }
    read(v,stop.readings);
  }
}
console.log(doc.trials.length,'registered releases verified on Collider columns and geometry');
