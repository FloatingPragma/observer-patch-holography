#!/usr/bin/env node
// LDC supplies the wiring, charged swap columns and continuous control.
// The registered matching and its two-word exponential are evaluated here.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [root,option]=process.argv.slice(2);
assert.ok(!option||option==='--pilot');
assert.ok(root,'node collision.mjs PATH_TO_LDC');
const local=name=>JSON.parse(readFileSync(new URL(name,import.meta.url)));
const file=name=>pathToFileURL(resolve(root,name));
const result=local('collision.json'), route=local('../local_energy/binding.json');
const {owners,start}=result;
assert.deepEqual(owners,route.sites.slice(start,start+10));
assert.equal(result.manifest_sha256,route.manifest_sha256);
assert.deepEqual(route.layers[0].filter(j=>j>=start-1 && j<=start+9),[start+4]);
const {enrolledBall}=await import(file('docs/LSS/native-preparation.js'));
const {seed,wiring}=enrolledBall({level:202,observer:owners[4],radius:6});
assert.equal(String(seed),'2026120202');
const peers={};
for(const id of owners){
  const index=wiring.index.get(id);
  assert.ok(Number.isInteger(index));
  peers[id]=owners.filter(p=>wiring.peers.slice(3*index,3*index+3).includes(wiring.index.get(p)));
}
for(let i=1;i<10;i++){
  assert.ok(peers[owners[i]].includes(owners[i-1]));
  assert.ok(peers[owners[i-1]].includes(owners[i]));
}
const pilot=option?await import(file('science/reciprocal_seam_v4/kernel.mjs')):null;
if(pilot)assert.equal(pilot.variant,'continuous_repair');
const bytes=readFileSync(file('docs/LSS/engine/lss.wasm'));
const digest=createHash('sha256').update(bytes).digest('hex');
if(pilot)assert.equal(digest,pilot.digest);
assert.equal(digest,'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance:{exports:k}}=await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(),1);
const near=(x,y)=>assert.ok(Math.abs(x-y)<2e-12,x+' vs '+y);
const g=Math.PI/4;
function trial(a,b){
  assert.equal(k.electric_term_count(1,a,b),1);
  const [x,y,twice,coin,collar,f]=Array.from({length:6},(_,i)=>k.electric_term_value(1,a,b,0,i));
  assert.deepEqual([x,y,twice,coin,collar,f],[b,a,2,-1,0,k.electric_charge_thirds(b)-k.electric_charge_thirds(a)]);
  let continuous=null;
  if(pilot){
    const h=pilot.compile(peers,owners.slice(4,6),[[0,1]],{tags:[a,b],field:[0],marks:[0]});
    const {p}=pilot.read(h,pilot.evolve(h,pilot.sharp(h),1));
    continuous=Array.from(p).reduce((v,z,i)=>v+(h.words[i].field[0]===0?0:z),0);
  }
  const d=f*f/216, w=Math.hypot(g,d), s=Math.sin(w)/w;
  // Relative amplitudes (cos(w)+i d s, i g s) on a distinct pair.
  const transfer=a===b?0:(g*s)**2;
  const odd=a===b?0:(Math.cos(w)**2+((d-g)*s)**2)/2;
  return {f,transfer,odd,continuous};
}
const records={};
for(const [name,arm] of Object.entries(result.arms)){
  const labels=Array.from(arm.word,Number);
  let field=0,square=0;
  for(const [i,x] of labels.entries()){
    field+=k.electric_charge_thirds(x);square+=field*field;
    if(i===4 || i===9)assert.equal(field,0);
  }
  assert.equal(square,28);
  for(const b of labels[5]===1?[1,2,3]:[labels[5]]){
    const t=trial(labels[4],b);
    assert.equal(t.f,arm.transfer_thirds);
    near(t.transfer,arm.charged_probability);
    near(t.odd,arm.odd_terminal);
    near(t.f*t.f*t.transfer/18,arm.field_gain);
    near(12*g*(arm.odd_initial-t.odd),arm.exchange_drop);
    if(pilot)near(t.continuous,0);
    records[name]=t;
  }
}
const vacancy=trial(5,0);
if(pilot)near(vacancy.continuous,vacancy.transfer);
assert.ok(vacancy.transfer>.499);
console.log(JSON.stringify({seed:String(seed),owners,digest,records,vacancy},null,2));
