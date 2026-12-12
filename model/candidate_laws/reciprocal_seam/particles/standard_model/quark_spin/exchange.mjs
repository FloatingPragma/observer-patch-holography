// Exact interference on the four enrolled Level 1 antennas and independent copies.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const local=name=>new URL(name, import.meta.url);
const read=name=>JSON.parse(readFileSync(local(name)));
const hash=bytes=>createHash('sha256').update(bytes).digest('hex');
const digest=name=>hash(readFileSync(local(name)));
const {values}=parseArgs({options:{archive:{type:'string'},ldc:{type:'string'},write:{type:'boolean'}}});
const root=resolve(values.ldc??fileURLToPath(local('../../../../../../../large-defect-collider/')));
const binary=readFileSync(resolve(root,'docs/LSS/engine/lss.wasm'));
const reader=resolve(root,'docs/LSS/electric-field.js');
const pins=read('../../../openwave/row_12/closed_components/native-columns.json');
assert.equal(hash(binary),pins.wasm_sha256);
assert.equal(hash(readFileSync(reader)),pins.reader_sha256);
const kernel=(await WebAssembly.instantiate(binary)).instance.exports;
const {materialTerms}=await import(pathToFileURL(reader));
const charge=[0,1,1,1,0,-3,-3];
const swap=charge.map((x,a)=>charge.map((y,b)=>{
  const terms=materialTerms(kernel,'exchange',a,b);
  assert.equal(terms.length,1);
  const [t]=terms;
  assert.deepEqual([t.left,t.right,t.collar,t.amplitudeHalves,t.changeThirds],[b,a,null,2,y-x]);
  if(a<6 && b<6){
    const [idle]=materialTerms(kernel,'repair',a,b);
    assert.deepEqual([idle.left,idle.right,idle.collar,idle.amplitudeHalves,idle.changeThirds],[a,b,null,2,0]);
  }
  return t;
}));

const src='../../../openwave/row_13/recovered_constituents/';
const archive=read(src+'readings.json'), detector=read(src+'native-detector.json');
const folder=resolve(values.archive??('/Volumes/My Passport/OPH Universes/Reciprocal Seam/'+archive.release+'/observations'),'level1');
const raw=readFileSync(resolve(folder,'manifest.json'));
const m=JSON.parse(raw);
assert.equal(hash(raw),'af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3');
for(const d of [detector,archive]){
  assert.equal(d.level1_manifest_sha256,hash(raw));
  assert.equal(d.release,m.release);
}
assert.equal(digest('../../../coupled/electric_run.cpp'),m.electric_kernel_sha256);
const data=name=>{
  const bytes=readFileSync(resolve(folder,'material',name));
  assert.equal(hash(bytes),m.files['level1/material/'+name].sha256);
  return bytes;
};
const neighbours=data('neighbors.u32'), reverse=data('reverse.u8'), rows=data('rows.u8'), electric=data('electric.i8');
const owners=Array.from({length:m.owners},(_,i)=>i);
const graph=owners.map(i=>{
  const enrolled=[];
  for(let p=0;p<3;p++){
    const j=neighbours.readUInt32LE(4*(3*i+p)), q=reverse[3*i+p];
    assert.equal(neighbours.readUInt32LE(4*(3*j+q)),i);
    assert.equal(reverse[3*j+q],p);
    const ok=!!((rows[48*i+7]&(1<<p)) && (rows[48*j+7]&(1<<q)));
    assert.equal(ok,electric.readInt8(8*i+p)!==-128);
    if(ok){
      assert.equal(electric.readInt8(8*i+p)+electric.readInt8(8*j+q),0);
      enrolled.push(j);
    }
  }
  return enrolled.sort((a,b)=>a-b);
});
assert.equal(graph.flat().length,210);
const pred=owners.map(()=>null), queue=[0];
for(const i of queue)for(const j of graph[i])if(j!==0 && pred[j]===null){pred[j]=i;queue.push(j);}
assert.equal(queue.length,80);
function up(i){return i===null?[]:[i,...up(pred[i])];}
function path(i,j){
  const a=up(i), b=up(j);
  while(a.length>=2 && b.length>=2 && a.at(-2)===b.at(-2)){a.pop();b.pop();}
  return [...a,...b.reverse().slice(1)];
}
// A returned transposition leaves the path interior unchanged.
function transpose(stock,flux,p){
  const step=i=>{
    const u=p[i],v=p[i+1],t=swap[stock[u]][stock[v]];
    stock[u]=t.left;stock[v]=t.right;
    if(pred[u]===v)flux[u]+=t.changeThirds;
    else{assert.equal(pred[v],u);flux[v]-=t.changeThirds;}
  };
  for(let i=0;i<p.length-1;i++)step(i);
  for(let i=p.length-3;i>=0;i--)step(i);
}
function* permutations(xs){
  if(!xs.length){yield [];return;}
  for(const x of xs)for(const rest of permutations(xs.filter(y=>y!==x)))yield [x,...rest];
}
function sign(xs){
  let s=1;
  for(let i=0;i<xs.length;i++)for(let j=0;j<i;j++)if(xs[j]>xs[i])s=-s;
  return s;
}
// Three exterior triplets J[a], contracted with epsilon. Retain the logical label for dephasing.
const colours=[1,2,3], singlet=[];
for(const abc of permutations(colours)){
  const [a,b,c]=abc;
  const pair=k=>permutations(colours.filter(i=>i!==k));
  for(const x of pair(a))for(const y of pair(b))for(const z of pair(c))
    singlet.push({tips:[...x,...y,...z],logical:abc.join(''),
      phase:sign(abc)*sign([a,...x])*sign([b,...y])*sign([c,...z])});
}
assert.equal(singlet.length,48);
const copies=singlet.flatMap(x=>singlet.map(y=>({tips:[...x.tips,...y.tips],phase:x.phase*y.phase})));
const pair=(a,b)=>a.map((v,i)=>path(v,b[i]));
function compare(stocks,tips,branches,tours){
  const amplitudes=new Map(branches.map(t=>[t.tips.join(''),t]));
  assert.equal(amplitudes.size,branches.length);
  let real=0,dephased=0;
  for(const b of branches){
    const state=[...stocks],flux=owners.map(()=>0);
    tips.forEach((pos,i)=>state[pos]=b.tips[i]);
    for(const p of tours)transpose(state,flux,p);
    assert.ok(flux.every(x=>x===0));
    assert.ok(owners.every(i=>tips.includes(i)?charge[state[i]]===1:state[i]===stocks[i]));
    const returned=amplitudes.get(tips.map(i=>state[i]).join(''));
    if(!returned)continue;
    real+=b.phase*returned.phase;
    if(b.logical===returned.logical)dephased+=b.phase*returned.phase;
  }
  return {real_numerator:real,arms:branches.length,bookings:tours.reduce((s,p)=>s+2*p.length-3,0),
    ...(branches===singlet?{dephased_numerator:dephased}:{})};
}
function antenna(pack,kind,source){
  const {mother_observers:mothers,retained_colour_pairs:pairs,raw_facing_cut_sums:cuts}=source;
  const tips=pairs.flat(), charged=kind!=='neutral', free=pack.vacant_spectators;
  const prep=pack.comparisons[kind][charged?String(Math.min(...free)):'neutral'].star_envelopes.joined;
  assert.deepEqual(prep.mothers,mothers);
  const initial=owners.map(()=>0);
  for(const i of pack.centres){
    initial[i]=5;
    graph[i].forEach((site,index)=>initial[site]=index+1);
  }
  for(const i of [...prep.missing_colours,...prep.missing_weaks])initial[i]=0;
  if(charged)initial[Math.min(...free)]=5;
  const total=xs=>xs.reduce((s,x)=>s+charge[x],0);
  assert.equal(total(initial),0);
  const regions=pairs.map((p,i)=>[...p,mothers[i]]);
  for(const [a,b] of pairs)assert.ok(source.odd_port_comparisons.some(o=>o.owners[0]===a&&o.owners[1]===b&&o.odd_probability==='1'));
  assert.deepEqual(regions.map(r=>total(r.map(i=>initial[i]))),cuts);
  const [a,b]=[0,1,2].filter(i=>cuts.filter(x=>x===cuts[i]).length===2);
  const joint=pair(regions[a],regions[b]);
  const reversePair=path(...pairs[a]);
  const inside=compare(initial,tips,singlet,joint);
  const inverted=compare(initial,tips,singlet,[...joint,reversePair]);
  assert.equal(inside.real_numerator,-48);
  assert.equal(inside.dephased_numerator,0);
  assert.equal(inverted.real_numerator,48);
  // Three further disjoint intact stars. Reproduce the same cuts, with a separate return lower if needed.
  const more=pack.centres.filter(i=>!mothers.includes(i)).slice(0,3);
  assert.equal(initial[more[0]],5);
  const other=more.map(c=>[...graph[c].slice(0,2),c]);
  const stocked=[...initial], second=other.flatMap(r=>r.slice(0,2));
  for(const [i,c] of more.entries()){
    stocked[c]=initial[mothers[i]];
    stocked[graph[c][2]]=0;
  }
  const spectator=charged?free.find(i=>!initial[i]):null;
  if(charged)stocked[spectator]=5;
  assert.equal(total(stocked),0);
  assert.equal(new Set([...regions.flat(),...other.flat()]).size,18);
  assert.deepEqual(other.map(r=>total(r.map(i=>stocked[i]))),cuts);
  const between=regions.map((r,i)=>compare(stocked,[...tips,...second],copies,pair(r,other[i])));
  const both=compare(stocked,[...tips,...second],copies,pair(regions.flat(),other.flat()));
  assert.ok(between.every(v=>v.real_numerator*3===v.arms));
  assert.equal(both.real_numerator,both.arms);
  const empty=owners.filter(i=>!initial[i] && !mothers.includes(i));
  return {regions,cuts,equal_regions:[a,b],inside,one_extra_reversal:inverted,
    other_regions:other,other_return_lower:spectator,between,whole_six_tip_copies:both,
    frame_vacancies:empty};
}
const panels={};
for(const [order,cases] of Object.entries(detector.sources))for(const [kind,source] of Object.entries(cases))
  panels[order+'_'+kind]=antenna(archive.packings[order],kind,source);
const result={release:archive.release,manifest_sha256:hash(raw),wasm_sha256:pins.wasm_sha256,
  reader_sha256:pins.reader_sha256,protocol_sha256:digest('PROTOCOL.md'),detector_sha256:digest(src+'native-detector.json'),
  sources_sha256:digest(src+'readings.json'),tree_parent:pred,panels};
const file=local('exchange.json');
if(values.write)writeFileSync(file,JSON.stringify(result,null,2)+'\n');
else assert.deepEqual(result,JSON.parse(readFileSync(file)));
console.log('Checked the four colour singlets, their logical dephasings and disjoint copies on one enrolled tree.');
