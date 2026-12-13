#!/usr/bin/env node
// Registered two-contact rotation with native Level 1 ports and Wasm writes.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
const [root]=process.argv.slice(2);
assert.ok(root,'node screen.mjs PATH_TO_LDC');
const file=x=>pathToFileURL(resolve(root,'docs/LSS',x));
const data=JSON.parse(readFileSync(new URL('screen.json',import.meta.url)));
const {enrolledSphere}=await import(file('native-preparation.js'));
const {seed,wiring:w}=enrolledSphere({level:1});
assert.equal(String(seed),'2026120113');
for(const [x,y] of [[2,5],[5,21],...data.owners.map((x,j)=>[x,data.exterior_ports[j]])]){
  for(const [a,b] of [[x,y],[y,x]]){
    const off=w.index.get(a)*3;
    assert.ok(w.peers.slice(off,off+3).includes(w.index.get(b)));
  }
}
const bytes=readFileSync(file('engine/lss.wasm'));
const digest=createHash('sha256').update(bytes).digest('hex');
assert.equal(digest,'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance:{exports:k}}=await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(),1);
function swap(a,b){
  assert.equal(k.electric_term_count(1,a,b),1);
  const t=Array.from({length:6},(_,j)=>k.electric_term_value(1,a,b,0,j));
  assert.deepEqual(t,[b,a,2,-1,0,k.electric_charge_thirds(b)-k.electric_charge_thirds(a)]);
  return t[5];
}
const jump=swap(5,1);
assert.equal(jump,4);
assert.equal(swap(1,5),-jump);
assert.equal(swap(1,1),0);
const rotate=([x,y],t)=>[Math.cos(t)*x+Math.sin(t)*y,Math.cos(t)*y-Math.sin(t)*x];
function visit(v,e,j){
  const g=Math.PI/4,d=(e[j+1]-e[j])/2,m=e[j]+d+g;
  const w=Math.hypot(g,d),s=Math.sin(w)/w,c=Math.cos(w);
  const [[a,b],[x,y]]=v.slice(j,j+2);
  const z=v.map((u,i)=>rotate(u,e[i]));
  z[j]=rotate([c*a-s*(d*b+g*y),c*b+s*(d*a+g*x)],m);
  z[j+1]=rotate([c*x+s*(d*y-g*b),c*y+s*(g*a-d*x)],m);
  return z;
}
for(const arm of Object.values(data.responses))for(const [key,sign] of [['plus',1],['minus',-1]]){
  const field=[0,1,2].map(i=>arm.pattern.map((f,j)=>sign*f+(i<=j?-2:jump-2)));
  const e=field.map(t=>t.reduce((s,h)=>s+h*h,0)/108);
  let v=[0,1,2].map(()=>[1/Math.sqrt(3),0]);
  const p=[0,0,0];
  for(let n=1;n<=data.sweeps;n++){
    for(const j of [0,1])v=visit(v,e,j);
    v.forEach(([x,y],i)=>p[i]+=(x*x+y*y)/data.sweeps);
  }
  p.forEach((u,i)=>assert.ok(Math.abs(u-arm[key].lower[i])<2e-12));
  console.log(arm.pattern,key,p);
}
