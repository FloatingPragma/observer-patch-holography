// Exact Collider acquisitions on the archived radius-24 aperture. No mode filter.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const args=process.argv.slice(2);
assert(args.length===1 || (args.length===2 && args[1]==='--save'),
  'Usage: node interior.mjs COLLIDER [--save]');
const engine=pathToFileURL(resolve(args[0],'docs/LSS/electric-field.js'));
const sha=x=>createHash('sha256').update(readFileSync(x)).digest('hex');
assert.equal(sha(engine),'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField,rational:q,showFraction:show}=await import(engine.href);
const camera=new URL('../../row_04/phase-aperture.json',import.meta.url);
const halo=new URL('../../row_04/persistence-halo.json',import.meta.url);
assert.equal(sha(camera),'de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020');
assert.equal(sha(halo),'ce0d31c8f67577f74d7dadfe7180983676201466ad2c3433eeae716010045f31');
const inner=JSON.parse(readFileSync(camera)), outer=JSON.parse(readFileSync(halo));
const manifest=new URL('../../../runs/level202-r7904/manifest.json',import.meta.url);
const {release,run}=JSON.parse(readFileSync(manifest));
assert.equal(release,'20261203-electric-seams-v1');
assert.equal(run,'level202-r7904');
assert.equal(sha(manifest),inner.manifest_sha256);
assert.equal(outer.inner_sha256,sha(camera));

const zero=q(0), add=(x,y)=>q(x.n*y.d+x.d*y.n,x.d*y.d);
const sub=(x,y)=>add(x,q(-y.n,y.d)), mul=(x,y)=>q(x.n*y.n,x.d*y.d);
const div=(x,y)=>q(x.n*y.d,x.d*y.n);
const sum=xs=>xs.reduce(add,zero), eq=(x,y)=>assert.deepEqual(x,y);
const sides=f=>f.map((v,i)=>[v,f[(i+1)%6]]);
const active=row=>row[2]!==null, key=(a,b)=>a<b?a+'_'+b:b+'_'+a;
const slots=new Map([...inner.gateways,...outer.gateways].filter(active)
  .sort(([a,b],[c,d])=>a-c || b-d).map(([a,b],i)=>[key(a,b),outer.enrolled_slots[i]]));
const edges=inner.gateways.filter(active).map(row=>row.slice(0,2));
const peers=new Map(inner.sites.map(([u])=>[u,[]]));
for(const [a,b] of edges){ peers.get(a).push(b); peers.get(b).push(a); }
const faces=[];
function visit(p){
  const ns=peers.get(p.at(-1));
  if(p.length===6){
    if(ns.includes(p[0]) && p[1]<p[5]) faces.push(p);
    return;
  }
  for(const u of ns) if(u>p[0] && !p.includes(u)) visit([...p,u]);
}
for(const [u] of peers) visit([u]);
faces.sort((x,y)=>{ const i=x.findIndex((v,j)=>v!==y[j]); return i<0?0:x[i]-y[i]; });
eq(faces.length,188);
const rims=faces.map(f=>sides(f).map(p=>key(...p)));
const adjacent=i=>rims.flatMap((r,j)=>i!==j && r.some(k=>rims[i].includes(k))?[j]:[]);
const center=faces.findIndex((_,i)=>adjacent(i).length===6);
eq(center,6);
const ids=[center,...adjacent(center)];
const oriented=ids.map(i=>{
  const f=faces[i];
  return i!==center && sides(f).some(([a,b])=>sides(faces[center]).some(([c,d])=>a===c && b===d))
    ?[f[0],...f.slice(1).reverse()]:f;
});
const taps=[], index=new Map();
const cycles=oriented.map(f=>sides(f).map(([a,b])=>{
  const name=key(a,b);
  if(!index.has(name)){
    index.set(name,taps.length+1);
    taps.push({from:Math.min(a,b),to:Math.max(a,b),slots:slots.get(name)});
  }
  return (a<b?1:-1)*index.get(name);
}));
eq(taps.length,30);
for(const rim of cycles.slice(1)) eq(rim.filter(i=>cycles[0].includes(-i)).length,1);
for(const tap of taps) eq(tap.slots.length,2);

function acquire(h,central,ring){
  const field=new ElectricField(edges,faces);
  for(const [j,i] of ids.entries()){
    const polarity=faces[i][1]===oriented[j][1]?1:-1;
    field.faces.get(faces[i].join(',')).magnetic=q(polarity*(j===0?central:ring));
  }
  const records=[];
  for(let n=0;n<=8;n++){
    if(n) field.step(h);
    records.push({n,out:taps.map(p=>field.read(p.from,p.to)),peer:taps.map(p=>field.read(p.to,p.from))});
  }
  return records;
}

// The receiver knows the signed circuits and the paired readings only.
function reduce(records){
  return records.map(({n,out,peer},i)=>{
    eq(n,i);
    out.forEach((x,j)=>eq(add(x,peer[j]),zero));
    const [u,...around]=cycles.map(rim=>sum(rim.map(k=>k>0?out[k-1]:peer[-k-1])));
    return {u,around,lap:sub(mul(q(6),u),sum(around))};
  });
}
function trial(h){
  const inputs={flat:[10,7],pilot:[1,1],curved:[1,0],reverse:[-10,-7],blank:[0,0]};
  const arms=Object.entries(inputs).map(([name,launch])=>{
    const records=acquire(h,...launch);
    return {name,launch,records,signal:reduce(records)};
  });
  const [flat,pilot,curved,reverse,blank]=arms.map(v=>v.signal);
  const bend=x=>sub(sub(mul(q(2),x[1].u),x[2].u),x[0].u);
  flat[1].around.forEach(y=>eq(y,flat[1].u));
  assert(flat[1].u.n!==0n && pilot[1].lap.n!==0n);
  eq(pilot[1].u,zero);
  const mu=div(bend(flat),flat[1].u), a=div(bend(pilot),pilot[1].lap);
  const naive=div(bend(curved),curved[1].u);
  eq(naive,mul(q(7),a));
  eq(a,mul(h,h)); eq(mu,zero);
  for(let i=0;i<flat.length;i++){
    eq(add(reverse[i].u,flat[i].u),zero);
    eq(blank[i].u,zero);
  }
  let predictions=0;
  for(const {signal} of arms) for(let i=1;i<signal.length-1;i++){
    const {u,lap}=signal[i];
    eq(add(signal[i+1].u,signal[i-1].u),sub(mul(sub(q(2),mu),u),mul(a,lap)));
    if(i>=2) predictions++;
  }
  const planted=q(1,9);
  const shifted=sub(flat[2].u,mul(planted,flat[1].u));
  eq(div(sub(sub(mul(q(2),flat[1].u),shifted),flat[0].u),flat[1].u),planted);
  return {h,mu,a,naive,flatFirst:flat[1].u,flatSecond:flat[2].u,
    scalarControl:{planted,second:shifted},predictions,arms};
}
const result={release,run,run_sha256:sha(manifest),camera_sha256:sha(camera),halo_sha256:sha(halo),
  engine_sha256:sha(engine),reader_sha256:sha(new URL(import.meta.url)),ids,taps,cycles,
  scope:'Commissioned pulse on the 188 enrolled hexagons. One update per local record. Signs in e/3.',
  native:trial(q(1,3)),changed:trial(q(1,4))};
const file=new URL('interior.json',import.meta.url);
const text=JSON.stringify(result,(_,v)=>typeof v?.n==='bigint'?show(v):v)+'\n';
if(args[1]) writeFileSync(file,text,{flag:'wx'});
else eq(readFileSync(file,'utf8'),text);
console.log('Interior gap coefficient 0. Curved pulse without spatial correction:',show(result.native.naive));
