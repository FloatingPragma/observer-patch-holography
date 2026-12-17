// Use the pinned Collider's free comparison on each single-mark orbit.
// At most one active contact can move the mark. All other exchanges
// are identities. The call to free includes every electric price once.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';

function source(file,hash) {
  const x=readFileSync(join(process.argv[2],'docs/LSS',file),'utf8').replaceAll('\r\n','\n');
  assert.equal(createHash('sha256').update(x).digest('hex'),hash);
  return x;
}
const url=text=>'data:text/javascript;base64,'+Buffer.from(text).toString('base64');
const kernel=source('v5-kernel.js',
  '721d01a37db42cea1152741f27a328f88c7f370b8e8f1b8473de0b1f08045018');
const release=source('v5-release.js',
  'ea17eda7da716e9a383d2326124a7a6cedfd5a34d06b367a7205f5b6bd11bc68');
const {input,free,charges}=await import(url(
  release.replace("'./v5-kernel.js'",JSON.stringify(url(kernel)))+'\nexport {input,free,charges};\n'));

function orbit({tag,background,initial,order}) {
  const n=initial.length+1, q=charges[background]-charges[tag];
  const states=Array.from({length:n},(_,i)=>{
    const word=Array(n).fill(background);
    word[i]=tag;
    return input(word,initial.map((f,k)=>k<i?f+q:f));
  });
  const ready=Array(n).fill(0), groups=[];
  for(const k of order) {
    const j=Math.max(ready[k],ready[k+1]);
    (groups[j]??=[]).push(k);
    ready[k]=ready[k+1]=j+1;
  }
  return groups.map(group=>group.length && states.map((s,i)=>{
    const k=group.find(j=>j===i || j+1===i)??group[0];
    return free([s],[k,k+1],k).map(t=>{
      const j=t.word.indexOf(tag);
      assert.deepEqual(t.word,states[j].word);
      assert.deepEqual(t.fields,states[j].fields);
      return [j,...t.z];
    });
  }));
}

// The two spare contacts and the first line contact form a star.
// Route any data pair there by whole swaps and reverse the route
// after asking the two helpers. Keep both data orders coherent.
function meters(sizes) {
  const pair=columns=>{
    const word=[5,1,...columns], fields=Array(word.length-1).fill(-2);
    const second=[1,5,...columns], moved=[2,...fields.slice(1)];
    return [[input(word,fields)],[input(second,moved)]];
  };
  const project=v=>[5,1].map(a=>v.find(t=>t.word[0]===a)?.z??[0,0]);
  const pulse=pair([]).map(v=>project(free(v,[0,1],0)));
  const sign=pair([3,3]).map(v=>{
    for (const i of [2,1,3,2]) v=free(v,[0,i],i-1);
    return project(v.filter(t=>t.word[2]===3 && t.word[3]===3));
  });
  const parked=sizes.map(n=>{
    const t=input(Array(n).fill(1),Array(n-1).fill(-2));
    return free([t],[0,1],0)[0].z;
  });
  return {pulse,sign,parked};
}
// Replay a sharp primary on all registered contacts, retaining the
// weight of every failed local comparison. Sum over the private bit.
const material=await import(url(kernel));
function primary({stock,visits}) {
  const word=stock.slice(), weights=[], fields=[];
  for (const [i,j,flux,l,r] of visits) {
    let keep=0,miss=0,output;
    for (const t of material.repair(word[i],word[j],0)) {
      if (t.flux===flux && material.loads[t.left]===l && material.loads[t.right]===r) {
        if (output) assert.deepEqual(output,[t.left,t.right]);
        output=[t.left,t.right];
        keep+=t.amplitude**2;
      } else miss+=t.amplitude**2;
    }
    assert.ok(keep>0 && Math.abs(keep+miss-1)<1e-14);
    [word[i],word[j]]=output;
    fields.push(flux);
    weights.push(keep);
  }
  return {word,fields,weights};
}
const job=JSON.parse(readFileSync(0,'utf8'));
function transfer(plan) {
  const {word,fields,weights}=primary(plan);
  let state=input(word,fields);
  const stops=[];
  for (const [k,destination,charge] of plan.moves) {
    const edge=plan.visits[k].slice(0,2);
    const terms=free(free([state],edge,k),edge,k);
    const kept=terms.filter(t=>charge===undefined ? material.loads[t.word[destination]]===1 :
      charges[t.word[destination]]===charge);
    assert.equal(kept.length,1);
    const p=t=>t.z[0]**2+t.z[1]**2;
    assert.ok(Math.abs(terms.reduce((s,t)=>s+p(t),0)-1)<1e-12);
    weights.push(p(kept[0]));
    state=input(kept[0].word,kept[0].fields);
    if (destination===1) stops.push(state.fields);
  }
  return {word:state.word,fields:state.fields,weights,stops};
}
// H and Y are attached to a line vacancy or single by a fixed zero-field
// link. Keep that link internal and keep its exchange off. The states
// with the mark at i have a common holding phase for each charge seat.
function timed(request) {
  const {tag,background,initial}=request;
  const n=initial.length+1, q=charges[background]-charges[tag];
  const line=orbit(request);
  const order=request.order;
  const ready=Array(n).fill(0), layers=[];
  for (const j of order) {
    const k=Math.max(ready[j],ready[j+1]);
    (layers[k]??=[]).push(j);
    ready[j]=ready[j+1]=k+1;
  }
  const state=(i,h)=>{
    const word=Array(n).fill(background);
    word[i]=tag;
    return input([...word,...(h?[4,1]:[1,4])],
      [...initial.map((f,k)=>k<i?f+q:f),0,-h]);
  };
  const pulse=[0,1].map(h=>free([state(0,h)],[n,n+1],n).map(t=>[Number(t.word[n+1]===1),...t.z]));
  const holds=[];
  // Test both charge alternatives against every column of the isolated
  // release. Never apply two spectator prices in one matching.
  for (const h of [0,1]) {
    let ratio;
    layers.forEach((edges,l)=>line[l].forEach((col,i)=>{
      const k=edges.find(j=>j===i || j+1===i)??edges[0];
      const out=free([state(i,h)],[k,k+1],k);
      assert.equal(out.length,col.length);
      out.forEach(t=>{
        const j=t.word.indexOf(tag);
        const ref=state(j,h);
        assert.deepEqual(t.word,ref.word);
        assert.deepEqual(t.fields,ref.fields);
        const [,a,b]=col.find(([z])=>z===j);
        const [x,y]=t.z, w=a*a+b*b;
        ratio??=[(x*a+y*b)/w,(y*a-x*b)/w];
        const [r,s]=ratio;
        assert.ok(Math.hypot(x-a*r+b*s,y-b*r-a*s)<2e-13);
      });
    }));
    holds.push(ratio);
  }
  return {pulse,holds,line};
}
const answer=Array.isArray(job)?job.map(orbit):job.timed?job.timed.map(timed):job.plans?job.plans.map(primary):
             job.transfers?job.transfers.map(transfer):meters(job.sizes);
console.log(JSON.stringify(answer));
