// Registered v4 with the LDC charge and swap table, using a power series on full words.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const root = process.argv[2];
assert.ok(root, 'node probe.mjs PATH_TO_LDC');
const receipt = JSON.parse(readFileSync(new URL('probe.json', import.meta.url)));
const file = name => resolve(root, 'docs/LSS', name);
const {enrolledSphere,enrolledBall} = await import(pathToFileURL(file('native-preparation.js')));
const bytes = readFileSync(file('engine/lss.wasm'));
const digest = createHash('sha256').update(bytes).digest('hex');
assert.equal(digest,'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance:{exports:k}} = await WebAssembly.instantiate(bytes);
const q = x => k.electric_charge_thirds(Number(x));
const word = (a,b) => String(a)+'5'+String(b);
const near = (x,y) => assert.ok(Math.abs(x-y)<2e-11, [x,y].join(' vs '));
function add(map,w,x,y) {
  const [a,b] = map.get(w) ?? [0,0];
  map.set(w,[a+x,b+y]);
}
function step(v,active,fields,start) {
  const out = new Map(v);
  let term = v;
  for(let n=1; n<=36; n++) {
    const next = new Map();
    for(const [w,[x,y]] of term) {
      const f = [fields[1]+q(w[0])-q(start[0]),fields[0]-q(w[2])+q(start[2])];
      const a=Number(w[active]), b=Number(w[active+1]);
      assert.equal(k.electric_term_count(1,a,b),1);
      const [u,t,,,,delta] = Array.from({length:6},(_,i)=>k.electric_term_value(1,a,b,0,i));
      assert.deepEqual([u,t,delta],[b,a,q(b)-q(a)]);
      const z=w.slice(0,active)+u+t+w.slice(active+2);
      const g=Math.PI/4, H=(f[0]**2+f[1]**2)/108+g;
      add(next,w,H*y/n,-H*x/n);
      add(next,z,-g*y/n,g*x/n);
    }
    for(const [w,[x,y]] of next) add(out,w,x,y);
    term=next;
  }
  return out;
}

let checks=0;
for(const [name,row] of Object.entries(receipt.settings)) {
  const {holders:[l,m,r],pair:[a,b],fields}=row;
  const {wiring:w}=m===16?enrolledSphere({level:1}):enrolledBall({level:202,observer:m,radius:2});
  for(const x of [l,r]) for(const [i,j] of [[x,m],[m,x]]) {
    assert.ok(w.index.has(i)&&w.index.has(j));
    assert.ok([0,1,2].some(p=>w.peers[3*w.index.get(i)+p]===w.index.get(j)));
  }
  for(const [arm,values] of Object.entries(row.centre)) {
    const source=word(a,arm==='identical'?a:b);
    const single=['identical','sharp'].includes(arm);
    const h=Math.SQRT1_2;
    let v=new Map([[source,[single?1:h,0]]]);
    if(!single) v.set(word(b,a), arm==='phase'?[0,h]:[arm==='odd'?-h:h,0]);
    for(let n=0; n<=receipt.waits.at(-1); n++) {
      const j=receipt.waits.indexOf(n);
      if(j!==-1) {
        let norm=0,home=0;
        for(const [key,[x,y]] of v) {
          norm+=x*x+y*y;
          if(key[1]==='5') home+=x*x+y*y;
        }
        near(norm,1);
        near(home,values[j]);
        checks++;
      }
      v=step(v,1-(n%2),fields,source);
    }
  }
  console.log(name,'verified');
}
console.log(checks,'observations verified',digest);

const spheres=JSON.parse(readFileSync(new URL('spheres.json',import.meta.url)));
let paths=0, least=1;
for(const row of spheres.levels){
  const {wiring:w}=enrolledSphere({level:row.level});
  for(const trial of row.cases){
    const [a,b,c]=trial.owners;
    for(const [u,v] of [[a,b],[b,a],[b,c],[c,b]]) {
      assert.ok([0,1,2].some(i=>w.peers[3*w.index.get(u)+i]===w.index.get(v)));
    }
    const ref=spheres.predictions[trial.setting];
    const first=Number(trial.priorities[0]>trial.priorities[1]);
    const origin=trial.sampled_lower;
    for(const name of ['with_upper','erased']){
      let source=origin===0?'540':'450';
      if(name==='erased') source=source.replace('4','0');
      let v=new Map([[source,[1,0]]]);
      for(let n=0;n<=spheres.waits.at(-1);n++){
        const j=spheres.waits.indexOf(n);
        if(j!==-1){
          const freq=[0,0,0];
          for(const [word,[x,y]] of v) freq[word.indexOf('5')]+=x*x+y*y;
          freq.forEach((p,i)=>near(p,ref[name][j][origin][i]));
        }
        v=step(v,(first+n)%2,[0,trial.flux],source);
      }
    }
    least=Math.min(least,ref.difference_tv[spheres.waits.indexOf(4)][origin]);
    paths++;
  }
}
console.log(paths,'local paths verified on the small spheres. Minimum TV at count four',least);
