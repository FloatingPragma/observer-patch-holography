#!/usr/bin/env node
// An independent registered-v4 experiment on LDC's prepared ports and charged swaps.
// It never substitutes the continuous pilot or a reference release for a v4 run.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {spawnSync} from 'node:child_process';

const [root,...extra]=process.argv.slice(2);
assert.ok(root && (!extra.length || (extra.length===1 && extra[0]==='--pilot')),
  'node ldc.mjs PATH_TO_LDC [--pilot]');
const path=file=>resolve(root,file);
const load=name=>JSON.parse(readFileSync(new URL(name+'.json',import.meta.url)));
const report=load('separation'), reference=load('compatibility'), phase=load('phase');
const {enrolledBall,enrolledSphere}=await import(pathToFileURL(path('docs/LSS/native-preparation.js')));
const wasm=readFileSync(path('docs/LSS/engine/lss.wasm'));
const digest=createHash('sha256').update(wasm).digest('hex');
assert.equal(digest,'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(digest,JSON.parse(readFileSync(path('docs/LSS/engine/module.json'))).sha256);
const {instance:{exports:k}}=await WebAssembly.instantiate(wasm);
assert.equal(k.electric_abi_version(),1);
const labels=[0,1,2,3,4,5], Q=labels.map(x=>k.electric_charge_thirds(x));
assert.deepEqual(Q,[0,1,1,1,0,-3]);
const shift=labels.map(a=>labels.map(b=>{
  assert.equal(k.electric_term_count(1,a,b),1);
  const term=labels.map(j=>k.electric_term_value(1,a,b,0,j));
  assert.deepEqual(term,[b,a,2,-1,0,Q[b]-Q[a]]);
  return term[5];
}));
function near(x,y) {assert.ok(Number.isFinite(x)&&Math.abs(x-y)<2e-11,x+' vs '+y);}
const checkPath=(w,ids)=>ids.slice(1).map((b,i)=>{
  const slot=(x,y)=>[0,1,2].find(j=>w.peers[3*w.index.get(x)+j]===w.index.get(y));
  const slots=[slot(ids[i],b),slot(b,ids[i])];
  assert.ok(slots.every(Number.isInteger),'missing reciprocal port');
  return slots;
});
const small=enrolledSphere({level:1});
assert.equal(String(small.seed),'2026120113');
const smallSlots=checkPath(small.wiring,[0,16,12]);
const rim=enrolledBall({level:202,observer:report.positions[0],radius:9});
assert.equal(String(rim.seed),'2026120202');
const rimSlots=checkPath(rim.wiring,report.positions);
assert.equal(report.manifest_sha256,phase.manifest_sha256);
const schedule=[];
for(const [cut,rank] of report.priority.map((r,i)=>[i+1,r]).sort((a,b)=>a[1]-b[1])){
  let next=0;
  schedule.forEach((layer,n)=>{if(layer.some(i=>Math.abs(i-cut)===1))next=n+1;});
  (schedule[next]??=[]).push(cut);
}
assert.deepEqual(schedule,[[7,3],[8,2,6],[5,9,1],[4]]);

const add=(z,w,x,y)=>{
  const t=z.get(w);
  if(t){t[0]+=x;t[1]+=y;}else z.set(w,[x,y]);
};
const square=([x,y])=>x*x+y*y;
const total=v=>Array.from(v.values()).reduce((s,t)=>s+square(t),0);
const flux=(w,j,h=0)=>{
  for(let i=0;i<j;i++)h+=Q[w[i]];
  return h;
};

// One contact, including the phase of that link. On each two-word orbit
// exponentiate the scalar and the traceless part separately.
function step(v,j,live,h=0){
  const z=new Map();
  for(const [w,[x,y]] of v){
    const a=w[j-1],b=w[j],f=flux(w,j,h),u=f*f/108,g=Math.PI/4;
    if(!live||a===b){
      add(z,w,x*Math.cos(u)+y*Math.sin(u),y*Math.cos(u)-x*Math.sin(u));
      continue;
    }
    const r=w.slice(0,j-1)+b+a+w.slice(j+1), f2=f+shift[a][b];
    assert.equal(f2,flux(r,j,h));
    const d=(u-f2*f2/108)/2,t=u-d+g,omega=Math.hypot(g,d);
    const c=Math.cos(omega),s=Math.sin(omega)/omega;
    const re=x*Math.cos(t)+y*Math.sin(t),im=y*Math.cos(t)-x*Math.sin(t);
    add(z,w,c*re+d*s*im,c*im-d*s*re);
    add(z,r,-g*s*im,g*s*re);
  }
  return z;
}
function layer(v,n,live,h=0){
  for(let j=1;j<n;j++)v=step(v,j,live.includes(j),h);
  near(total(v),1);
  return v;
}

const sharp=w=>new Map([[w,[1,0]]]);
const probability=(v,w)=>square(v.get(w)??[0,0]);
const probes=reference.probes.registered;
for(const [i,tag] of ['2','3','5'].entries()){
  let v=sharp(tag+'11');
  // The fixed incoming field sets the first link to -2, the second to -1.
  for(const j of [2,1,2])v=layer(v,3,[j],-2-Q[tag]);
  near(probability(v,'11'+tag),probes.at_12_three_tags_235[i]);
}
for(const row of probes.occupied){
  let v=layer(sharp('51'),2,[1],row.initial_flux-Q[5]);
  near(probability(v,'15'),row.at_16_one);
  v=layer(v,2,[1],row.initial_flux-Q[5]);
  near(probability(v,'15'),row.at_16_two);
}

// The optional CLI pilot uses a different interaction. Check a common
// vacancy control before interpreting its absence of occupied exchange.
if(extra.includes('--pilot')){
  const pilot=await import(pathToFileURL(path('science/reciprocal_seam_v4/kernel.mjs')));
  assert.equal(pilot.variant,'continuous_repair');
  assert.equal(pilot.digest,digest);
  const {peers}=pilot.sphere();
  for(const [kind,other] of [['occupied',1],['vacancy',0]]){
    for(const r of probes[kind]){
      const H=pilot.compile(peers,[0,16],[[0,1]],{tags:[5,other],field:[r.initial_flux],marks:[0]});
      const {p}=pilot.read(H,pilot.evolve(H,pilot.sharp(H),2));
      const arrival=p.reduce((sum,x,i)=>sum+(H.words[i].tags[1]===5?x:0),0);
      near(arrival,other===1?0:r.at_16_two);
      if(other===1)assert.ok(r.at_16_two>.99);
    }
  }
  console.error('continuous_repair control verified on 0–16: two occupied refusals, two vacancy matches');
}

const sign=([a,b,c])=>(b-a)*(c-a)*(c-b)/2;
function launch(p){
  const v=new Map();
  // Enumerate the three missing colours and the two orders of each pair.
  const pairs=['12','21','23','32','31','13'];
  const missing=t=>6-Number(t[0])-Number(t[1]);
  for(const a of pairs)for(const b of pairs)for(const c of pairs){
    const m=[a,b,c].map(missing);
    const parity=sign(m)*[a,b,c].reduce((s,t,i)=>s*sign([...t,m[i]]),1);
    if(!parity)continue;
    for(let g=0;g<3;g++)for(let layout=0;layout<27;layout++){
      let w='',weight=parity*[-1,2,-1][g];
      for(const [i,t] of [a,b,c].entries()){
        const j=Math.floor(layout/3**i)%3;
        weight*=(-1)**j;
        w+=t.slice(0,j)+(i===g?4+p:5-p)+t.slice(j);
      }
      add(v,w+(4+p),weight/Math.sqrt(7776),0);
    }
  }
  assert.equal(v.size,3888);near(total(v),1);
  return v;
}

function read(v,first=false,mark=false){
  let zero=0,peak=0,plus=0,minus=0;
  const blocks=new Map(),det=new Map();
  for(const [w,[x,y]] of v){
    if(first?(w[2]>3||w[3]>3):flux(w,6)!==0)continue;
    zero+=x*x+y*y;
    if(!first&&[1,2,3,4,5].some(i=>Math.abs(flux(w,i))===3))peak+=x*x+y*y;
    const colour=[...w].filter(t=>t>0&&t<=3);
    const a=sign(colour.slice(0,3))*sign(colour.slice(3));
    add(det,w.replace(/[123]/g,'C'),a*x/6,a*y/6);
    // Project the local X,Y,Z signs, retaining the spectator record.
    const indices=Array.from(w.matchAll(/[123]/g),m=>m.index);
    const [i,j,k]=first?[0,1,2]:[0,3,1];
    if([i,j,k].some(r=>colour[r]==='3'))continue;
    const other=[...w];other[indices[i]]=other[indices[j]]='_';
    for(const sx of [1,-1])for(const sy of [1,-1]){
      const f=(colour[i]==='1'?1:sx)/2;
      const key=(sx*sy*(3-2*colour[k])>0?'+':'-')+sx+','+sy+other.join('')+(mark?colour[j]:'');
      if(colour[j]==='1')add(blocks,key,f*x,f*y);
      else add(blocks,key,sy*f*y,-sy*f*x);
    }
  }
  for(const [key,t] of blocks)if(key[0]==='+')plus+=square(t);else minus+=square(t);
  return {zero,both_odd:total(det),peak_nine:peak,plus,minus};
}

// Move the six occupied sites left into vacancies, without reading colours.
// A neutral block leaves zero on the vacated link, so a second translation
// repeats precisely the first six swaps. Include the intermediate peak.
function separate(v,gap){
  const out=new Map(), checked=new Set();
  for(const [w,t] of v){
    if(flux(w,6)!==0)continue;
    const left=w.slice(0,6);
    if(!checked.has(left)){
      checked.add(left);
      let tags='0'+left,peak=0,gain=0;
      for(let j=1;j<=6;j++){
        const a=tags[j-1],b=tags[j],f=flux(left,j-1);
        assert.equal(a,'0');
        const after=f+shift[a][b];
        assert.equal(after,flux(left,j));
        gain+=after*after-f*f;
        peak=Math.max(peak,gain);
        tags=tags.slice(0,j-1)+b+a+tags.slice(j+1);
      }
      assert.equal(tags,left+'0');assert.equal(gain,0);
      assert.ok(peak===4||peak===9);
    }
    out.set(left+'0'.repeat(gap)+w.slice(6),t);
  }
  return out;
}

// An additional terminal experiment on the zero-link reports. Activate
// just the original sixth contact. Idle phases do not affect this field count.
function feedback(v,gap){
  const j=6+gap;
  let field=0;
  for(const [w,t] of v){
    assert.ok(gap?w[j-1]==='0':w[j-1]>3);
    assert.ok(w[j]>0&&w[j]<=3);
    let f=0;
    for(const label of w){f+=Q[label];field+=square(t)*f*f/108;}
  }
  const after=step(v,j,true);
  let four=0;
  for(const [w,t] of after){
    const f=flux(w,j);
    assert.ok([0,1,4].includes(f));
    if(f===4)four+=square(t);
  }
  near(total(after),total(v));
  return {field,exchange:Math.PI*total(v)/4,four};
}

const results={};
for(const [p,name] of ['N','P'].entries()){
  let v=launch(p);
  for(let n=1;n<=2;n++){
    v=layer(v,10,schedule[n-1]);
    const actual=read(v,n===1);
    if(n===1){
      near(actual.zero,4/9);
      const target=phase.reports[name].registered;
      near(actual.plus,target.plus);near(actual.minus,target.minus);
    }else{
      const target=report.records['2'][name];
      for(const key of ['zero','both_odd','peak_nine'])near(actual[key],target[key]);
      near(actual.plus-actual.minus,target.across.mean);
      near(actual.plus+actual.minus,target.across.nonzero);
      const apart=separate(v,447);
      const after=read(apart), marked=read(apart,false,true);
      for(const key of Object.keys(actual))near(after[key],actual[key]);
      near(marked.plus,marked.minus);
      near(marked.plus+marked.minus,actual.plus+actual.minus);
      const together=feedback(separate(v,0),0),split=feedback(apart,447);
      near(together.field,split.field);near(together.exchange,split.exchange);
      near(split.four,0);
      results[name]={...actual,together,split,after_gap:after.plus-after.minus,marked:marked.plus-marked.minus};
    }
  }
}

const history={};
for(const rule of ['credited','consultations']){
  const run=spawnSync(process.execPath,[path('tools/causal-set.mjs'),'check','--level','1','--observers','0,16,12','--tip','16','--rule',rule],{encoding:'utf8'});
  assert.equal(run.status,0,run.stderr);
  const data=JSON.parse(run.stdout);
  assert.equal(data.source.seed,'2026120113');
  assert.equal(data.comparisons.length,3);
  assert.ok(data.comparisons.every(x=>x.same_sources_on_every_shared_event));
  for(const row of data.histories){
    const a=row.causal_set_rules;
    assert.ok(row.tip.journal_sealed&&a.no_cycle&&a.irreflexive&&a.antisymmetric&&a.transitive&&a.every_interval_finite);
  }
  history[rule]={tips:data.histories.map(x=>x.tip.used),events:data.histories.map(x=>x.causal_set_rules.events),
    shared:data.comparisons.map(x=>x.shared_events)};
}
console.log(JSON.stringify({law:'reciprocal_seam_v4',experiment:'registered tree, two layers',digest,
  level1:reference.range_manifest_sha256,smallSlots,history,level202:report.manifest_sha256,rimSlots,results},null,2));
