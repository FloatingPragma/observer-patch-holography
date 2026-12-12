// Native two-arm work and charge comparisons on a separately prepared rank-49 replica.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {colliderRevision} from './collider-revision.mjs';

const [checkout,wiringFile,mode,out]=process.argv.slice(2);
assert.ok(checkout && wiringFile && ['--write','--verify'].includes(mode) && out);
const revision=colliderRevision(checkout);
const digest=b=>createHash('sha256').update(b).digest('hex');
const normalized=file=>readFileSync(file,'utf8').replaceAll('\r\n','\n');
const root=pathToFileURL(resolve(checkout,'docs/LSS')+'/');
const wasm=readFileSync(new URL('engine/lss.wasm',root));
const script=new URL('electric-field.js',root);
const readerDigest=digest(normalized(script)),wiringDigest=digest(normalized(wiringFile));
assert.equal(digest(wasm),'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(readerDigest,'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
assert.equal(wiringDigest,'9ad23f0c879985a8aa91f055557dd4c89b409ddb6d7d7e64e92da3f6095367d0');
const {ElectricField,rational,showFraction,materialTerms}=await import(script);
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const chart=JSON.parse(normalized(wiringFile));
const {a,b}=chart.source,[track,bridge,rim]=chart.faces,edges=chart.edges.map(({a,b})=>[a,b]);
const sites=[...new Set(edges.flat())].sort((a,b)=>a-b);
const [join,peer,home,right,fourth,fifth]=track;
assert.deepEqual([home,peer,chart.source.rank,chart.source.outward],[a,b,49,-3]);
const seamPairs=route=>route.slice(1).map((v,i)=>[route[i],v]);
const reverse=track.toReversed();
// Measure an equal outgoing flux at the two home seams after the negative birth.
// The three coloured stocks close the charge budget on the registered faces.
const colours=rim.slice(2,5);
const drain=[join,bridge[5],bridge[4],bridge[3],...colours];
const seed=[
  ...seamPairs([peer,home,right,fourth,fifth,join]).map(([u,v])=>[u,v,rational(-3,2)]),
  [peer,join,rational(-3,2)],...seamPairs(drain).map(([u,v],i)=>[u,v,rational(i<4?-3:i-6)])];
const weigh=(q,s)=>rational(s.n*s.n*q.d*q.d-q.n*q.n*s.d*s.d,36n*q.d*q.d*s.d*s.d);
function checkGauss({f,stocks}){
  for(const [u,label] of stocks)assert.deepEqual(f.enclosed([u]),rational(kernel.electric_charge_thirds(label)));
}
function service(state,operation,u,v,choice=0){
  const {f,stocks}=state,record=f.compare(kernel,operation,stocks,u,v,choice);
  assert.deepEqual(record.peer,rational(-record.outward.n,record.outward.d));
  checkGauss(state);
  return record;
}
function prepare(coin,winding){
  const stocks=new Map(sites.map(s=>[BigInt(s),0]));
  stocks.set(BigInt(peer),6);colours.forEach((s,i)=>stocks.set(BigInt(s),1+i));
  const f=new ElectricField(edges,chart.faces,seed),state={f,stocks};checkGauss(state);
  const arm=service(state,'repair',home,peer,coin);
  if(arm.term.left===4)service(state,'exchange',home,peer);
  service(state,'exchange',peer,join);service(state,'exchange',join,bridge[5]);
  // Park the neutral outside the hexagon, then wind only the target charge.
  const cycle=[home,right,fourth,fifth,join,peer,home];
  if(winding!==0)for(const [u,v] of seamPairs(winding>0?cycle:cycle.toReversed()))
    service(state,'exchange',u,v);
  assert.equal(stocks.get(BigInt(home)),5);
  assert.ok(track.filter(x=>x!==home).every(x=>stocks.get(BigInt(x))===0));
  return {state,arm};
}
function reading(state){
  return track.map(u=>{
    const stock=state.stocks.get(BigInt(u));
    const load=stock===0?0:stock===6?2:1;
    return [load,showFraction(state.f.enclosed([u]))];
  });
}
function sweep(state,route,changed){
  const tape=[];
  for(const [u,v] of seamPairs(route)){
    const s=state.stocks.get(BigInt(u)),t=state.stocks.get(BigInt(v));
    // Alternate guard: full exchange at every single/vacancy contact in both orientations.
    const swap=changed && (s===0 && t>=1 && t<=5 || t===0 && s>=1 && s<=5);
    const operation=swap?'exchange':'repair';
    const terms=materialTerms(kernel,operation,s,t);assert.equal(terms.length,1);
    const record=service(state,operation,u,v);
    tape.push(record.term.changeThirds);
  }
  return tape;
}
const panel=[];
for(const winding of [-1,0,1]){
  let canonical;
  const heralds=[];
  for(let branch=0;branch<4;branch++){
    const {state,arm}=prepare(branch,winding);
    heralds.push([arm.term.coin,arm.term.collar,arm.term.left,arm.term.amplitudeHalves]);
    const signature=[...state.stocks.values(),...edges.map(([s,t])=>showFraction(state.f.read(s,t)))];
    if(canonical)assert.deepEqual(signature,canonical);
    canonical=signature;
  }
  // Each tip performs a separately booked and immediately reversed calibration exchange on a new copy.
  const tipControls=[peer,right].map(t=>{
    const {state}=prepare(0,winding),initial=state.f.read(home,t);
    const hit=service(state,'exchange',home,t);
    const received=reading(state);
    assert.deepEqual(received[track.indexOf(t)],[1,'-3']);
    service(state,'exchange',t,home);
    assert.deepEqual(reading(state)[track.indexOf(home)],[1,'-3']);
    return {tip:t,prior_thirds:showFraction(initial),after_thirds:showFraction(hit.outward),
      forced_work_c4:showFraction(weigh(initial,hit.outward)),received};
  });
  const releases=[];
  // Stop before completing a second circuit so a transported charge does not masquerade as stationary.
  for(const clockwise of [false,true])for(const changed of [false,true]){
    const {state}=prepare(0,winding),cycle=clockwise?track:reverse;
    const start=cycle.indexOf(home),route=Array.from({length:6},(_,i)=>cycle[(start+i)%6]);
    const before=reading(state),trial=sweep(state,route,changed);
    const arrivals=reading(state);
    assert.deepEqual(arrivals[track.indexOf(changed?route.at(-1):home)],[1,'-3']);
    const advanced=[];
    for(let n=0;n<3;n++){
      state.f.step();checkGauss(state);
      advanced.push({remote:showFraction(state.f.read(rim[2],rim[3])),reading:reading(state)});
      // Repeating the printed primary service on the live field gives a distinct detector occasion.
      assert.deepEqual(sweep(state,route,false),[0,0,0,0,0]);
    }
    releases.push({clockwise,changed,route,before,primary_current_thirds:trial,arrivals,advanced});
  }
  panel.push({winding,heralds,tipControls,releases});
}
assert.deepEqual(panel.map(r=>r.tipControls.map(t=>t.forced_work_c4)),[['1/2','-1/2'],['0','0'],['-1/2','1/2']]);
assert.notDeepEqual(panel[0].releases[0].advanced.map(r=>r.remote),panel[2].releases[0].advanced.map(r=>r.remote));
const receipt={release:'20261203-electric-seams-v1',run:chart.run,manifest_sha256:chart.manifestSHA256,
  collider_commit:revision,wasm_sha256:digest(wasm),reader_sha256:readerDigest,
  wiring_sha256:wiringDigest,source:[home,peer],rank:49,track,colours,neutral_park:bridge[5],
  work_rule:'Change in squared edge reading in thirds divided by 36, on the separately booked sharp swap.',
  field_reader:rim.slice(2,4),field_marks:[1,2,3],panel};
const text=JSON.stringify(receipt)+'\n';
if(mode==='--write')writeFileSync(out,text);
else assert.deepEqual(JSON.parse(normalized(out)),receipt);
console.log(JSON.stringify(panel.map(r=>({winding:r.winding,work:r.tipControls.map(t=>t.forced_work_c4),
  live:r.releases[0].primary_current_thirds,changed:r.releases[1].primary_current_thirds,remote:r.releases[0].advanced.map(t=>t.remote)}))));
