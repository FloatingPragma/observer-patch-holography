// Registered v4 on Collider ports. Compare detections with the exterior square
// of the same measured one-body gate. The two uppers are indistinguishable.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [root,option]=process.argv.slice(2);
assert.ok(root && (!option||option==='--write'),'node headon.mjs PATH_TO_LDC [--write]');
const file=name=>resolve(root,'docs/LSS',name);
const sha=b=>createHash('sha256').update(b).digest('hex');
const {enrolledBall}=await import(pathToFileURL(file('native-preparation.js')));
const bytes=readFileSync(file('engine/lss.wasm'));
assert.equal(sha(bytes),'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(sha(bytes),JSON.parse(readFileSync(file('engine/module.json'))).sha256);
const {instance:{exports:k}}=await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(),1);
const source=JSON.parse(readFileSync(new URL('../local_energy/binding.json',import.meta.url)));
assert.equal(source.manifest_sha256,'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac');
const n=44, sites=source.sites.slice(0,n),priority=source.priority.slice(0,n-1);
const {seed,wiring:w}=enrolledBall({level:202,observer:sites[n/2],radius:n/2+1});
assert.equal(String(seed),'2026120202');
const slot=(x,y)=>{
  assert.ok(w.index.has(x)&&w.index.has(y));
  const j=[0,1,2].find(t=>w.peers[3*w.index.get(x)+t]===w.index.get(y));
  assert.ok(Number.isInteger(j));
  return j;
};
const slots=sites.slice(1).map((b,i)=>[slot(sites[i],b),slot(b,sites[i])]);
const ready=sites.map(()=>0),layers=[];
for(const j of priority.map((_,i)=>i).sort((a,b)=>priority[a]-priority[b])){
  assert.notEqual(priority[j],priority[j+1]);
  const t=Math.max(ready[j],ready[j+1]);
  (layers[t]??=[]).push(j);
  ready[j]=ready[j+1]=t+1;
}
const columns={};
for(const a of [0,4])for(const b of [0,4]){
  assert.equal(k.electric_charge_thirds(a),0);
  assert.equal(k.electric_term_count(1,a,b),1);
  const col=Array.from({length:6},(_,i)=>k.electric_term_value(1,a,b,0,i));
  assert.deepEqual(col,[b,a,2,-1,0,0]);
  columns[String(a)+b]=col;
}
// The vacuum pair is fixed. A single undergoes (I+S)/2-i(I-S)/2.
// A doubly occupied contact is fixed under v4. In the free control
// it picks up the determinant of the one-body matrix instead.
const blank=size=>({r:new Float64Array(size),i:new Float64Array(size)});
// x and y are indices of the two exchanged outputs. Obtain the orientation
// and coefficients from the verified Collider columns.
const swapped=['40','04'].map(key=>columns[key][0]===4?0:1);
assert.deepEqual(swapped,[1,0]);
const coeff=columns['40'][2]/4;
function mix(v,x,y){
  const indices=[x,y];
  x=indices[swapped[1]];y=indices[swapped[0]];
  const dr=(v.r[x]-v.r[y]-v.i[x]+v.i[y])*coeff;
  const di=(v.i[x]-v.i[y]+v.r[x]-v.r[y])*coeff;
  v.r[x]-=dr;v.i[x]-=di;v.r[y]+=dr;v.i[y]+=di;
}
function pair(v,j,free){
  for(let a=0;a<j;a++)mix(v,n*a+j,n*a+j+1);
  for(let b=j+2;b<n;b++)mix(v,n*j+b,n*(j+1)+b);
  if(free){
    const h=n*j+j+1;
    [v.r[h],v.i[h]]=[v.i[h],-v.r[h]];
  }
}
const norm=(v,x)=>v.r[x]**2+v.i[x]**2;
function pulse(center,q){
  const v=blank(n);
  for(let i=-3;i<=3;i++){
    const a=Math.cos(Math.PI*i/8)/2;
    v.r[center+i]=a*Math.cos(q*i);
    v.i[center+i]=a*Math.sin(q*i);
  }
  return v;
}
function exterior(l,r){
  const out=blank(n*n);
  for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
    const j=n*x+y;
    out.r[j]=l.r[x]*r.r[y]-l.i[x]*r.i[y]-l.r[y]*r.r[x]+l.i[y]*r.i[x];
    out.i[j]=l.r[x]*r.i[y]+l.i[x]*r.r[y]-l.r[y]*r.i[x]-l.i[y]*r.r[x];
  }
  return out;
}
function read(v){
  let total=0,left=0,right=0,adjacent=0,ends=0,square=0;
  for(let x=0;x<n;x++)for(let y=x+1;y<n;y++){
    const p=norm(v,n*x+y);
    total+=p;left+=p*x;right+=p*y;square+=p*(y-x)**2;
    if(y-x===1)adjacent+=p;
    if(!x||y===n-1)ends+=p;
  }
  assert.ok(Math.abs(total-1)<2e-12);
  return {left,right,gap:right-left,sd:Math.sqrt(square-(right-left)**2),adjacent,ends};
}
function run(denominator,direction){
  const q=Math.PI/denominator*(direction==='inward'?1:-1);
  const l=pulse(15,q),r=pulse(28,-q);
  const v=exterior(l,r),f=exterior(l,r);
  const records=[];
  let maxError=0;
  for(let count=0;count<=12*layers.length;count++){
    if(count)for(const j of layers[(count-1)%layers.length]){
      mix(l,j,j+1);mix(r,j,j+1);
      pair(v,j,false);pair(f,j,true);
    }
    const d=exterior(l,r);
    let tv=0;
    for(let i=0;i<n*n;i++){
      maxError=Math.max(maxError,Math.hypot(d.r[i]-f.r[i],d.i[i]-f.i[i]));
      tv+=Math.abs(norm(v,i)-norm(f,i))/2;
    }
    const registered=read(v),free=read(f);
    if(count%layers.length===0)records.push({count,registered,free,tv});
  }
  assert.ok(maxError<1e-12);
  return {denominator,direction,records};
}
const result={law:'reciprocal_seam_v4',release:source.release,level:202,seed,
  manifest_sha256:source.manifest_sha256,wasm_sha256:sha(bytes),sites,slots,priority,layers,columns,
  runs:[4,6].flatMap(d=>['inward','outward'].map(name=>run(d,name)))};
const target=new URL('headon.json',import.meta.url);
if(option)writeFileSync(target,JSON.stringify(result,(_,x)=>typeof x==='number'?Number(x.toFixed(12)):x,2)+'\n');
function check(a,b){
  if(typeof a==='number')return assert.ok(Math.abs(a-b)<2e-11);
  if(typeof a!=='object')return assert.equal(a,b);
  assert.deepEqual(Object.keys(a),Object.keys(b));
  for(const key of Object.keys(a))check(a[key],b[key]);
}
check(result,JSON.parse(readFileSync(target)));
for(const {denominator,direction,records} of result.runs)
  console.log(denominator,direction,records.map(({count,registered:p,free:f,tv})=>
    [count,...[p.gap,p.sd,p.adjacent,f.gap,f.adjacent,p.ends,tv].map(x=>x.toFixed(4))].join(' ')).join('\n'));
