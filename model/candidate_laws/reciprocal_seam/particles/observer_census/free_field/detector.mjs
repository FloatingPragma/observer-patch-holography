// Direct check with the unmodified Collider on each pair and its neighbours.
// The surrounding ring can move. Omitted faces are clamped for this test only.
import fs from 'node:fs';
import {pathToFileURL} from 'node:url';
import assert from 'node:assert/strict';
const {SphereField}=await import(pathToFileURL(process.argv[2]));
const tests=JSON.parse(fs.readFileSync(0,'utf8'));
const steps=16;
let hidden=0,leaks=0,checks=0;
for(const {left,right,corners,e,u,lambda,x} of tests){
  const chart={faces:corners.length,left,right,corners};
  const kick=left.map((a,i)=>(u[a]??0)-(u[right[i]]??0));
  const read=f=>f.E.reduce((s,y,i)=>s+y*BigInt(kick[i]),0n);
  const load=a=>new SphereField(chart).load(a.map(v=>({n:BigInt(v),d:1n})));
  const f=load(e),g=f.clone(),q=load(kick);
  const alone=load(left.map((a,i)=>Number(a===0)-Number(right[i]===0))).step();
  assert(alone.b.slice(2).some(v=>v!==0n),'Single-face control must leak');
  leaks++;
  // Alter every external magnetic reading, leaving the two inputs alone.
  for(let j=2;j<chart.faces;j++)g.kickFace(j,{n:BigInt(2*j-3),d:1n});
  const original=f.clone(),norm=read(q);
  let prev=1n,cur=BigInt(9-lambda),den=9n;
  assert.equal(read(f),BigInt(x));
  let changed=false;
  for(let n=1;n<=steps;n++){
    f.step();g.step();q.step();
    for(const field of [f,g]){
      assert.equal(read(field)*den,BigInt(x)*cur*field.den);
      checks++;
    }
    assert.equal(read(q)*den,norm*cur*q.den);
    assert(q.b.slice(2).every(v=>v===0n));
    for(let j=0;j<kick.length;j++){
      if(kick[j] && f.E[j]*g.den!==g.E[j]*f.den)changed=true;
      assert.equal(q.E[j]*den,BigInt(kick[j])*cur*q.den);
    }
    [prev,cur]=[cur,BigInt(18-lambda)*cur-81n*prev];
    den*=9n;
  }
  if(changed)hidden++;
  for(let n=0;n<steps;n++)f.step(undefined,true);
  assert(f.equals(original),'Inverse');
}
console.log(JSON.stringify({pairs:tests.length,steps,compared:checks,changed_input_seam: hidden,
  single_face_leaks:leaks,confined:tests.length,inverses:tests.length}));
