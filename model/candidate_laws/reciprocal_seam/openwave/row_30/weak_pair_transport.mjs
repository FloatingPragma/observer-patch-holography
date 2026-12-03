// Coherent two-branch reduction on two registered Level 202 births. Every
// branch uses the actual collider. The eraser and interferometers are supplied.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {decodeCamera} from '../../../../../../large-defect-collider/docs/LSS/player-camera.js';
import {ElectricField,materialTerms,rational,showFraction} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const browser=new URL('../../../../../../large-defect-collider/docs/LSS/',import.meta.url);
const read=path=>readFileSync(new URL(path,browser));
const sha=buf=>createHash('sha256').update(buf).digest('hex');
const wasm=read('engine/lss.wasm');
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const packet=read('data/player-electric/face.json');
assert.equal(sha(packet),JSON.parse(read('data/player-electric/manifest.json')).cameras.face.sha256);
const camera=decodeCamera(JSON.parse(packet));
const chart=JSON.parse(readFileSync(new URL('../row_29/finite-pulse.json',import.meta.url))).level_202_slice;
const donor=BigInt(chart.birth[0]), face=chart.closed_booked_route.map(BigInt);
const [red,green,blue]=chart.compensators.map(BigInt);
const rim=face.map((a,i)=>[a,face[(i+1)%face.length]]);
const links=[...rim,[donor,face[0]],[donor,red],[donor,green],[red,blue]];
const owners=[...new Set(links.flat())];
const h=rational(1,3);
const sources=[[face[0],donor],[face[1],face[2]]];
for (const [a,b] of links) assert(camera.gateways.some(g=>g.rank!==null &&
  ((BigInt(g.a)===a && BigInt(g.b)===b) || (BigInt(g.b)===a && BigInt(g.a)===b))));
assert.deepEqual(sources.map(([a,b])=>camera.gateways.find(g=>g.strict && BigInt(g.a)===a && BigInt(g.b)===b)?.rank),[10,20]);

function checkBalance({stocks,field}) {
  for (const x of owners) assert.deepEqual(field.enclosed([x]),rational(kernel.electric_charge_thirds(stocks.get(x))));
}

function birth([a,b],order) {
  const field=new ElectricField(links,[face],[[donor,red,rational(-2)],[donor,green,rational(-1)],[red,blue,rational(-1)]]);
  // The left input is the charged double; transport its absolute reference
  // from donor to that site along the open path, maintaining Gauss balance.
  const path=[donor,...face.slice(0,face.indexOf(a)+1)];
  for(let i=1;i<path.length;i++) field.write(path[i-1],path[i],rational(3));
  const stocks=new Map(owners.map(x=>[x,0]));
  for(const [x,s] of [[red,1],[green,2],[blue,3],[a,6]]) stocks.set(x,s);
  const arm={field,stocks}; checkBalance(arm);
  const n=materialTerms(kernel,'repair',6,0).findIndex(t=>t.left===order && t.coin===0);
  const {term}=field.compare(kernel,'repair',stocks,a,b,n);
  assert.deepEqual([term.collar,term.amplitudeHalves],[2,order===4?1:-1]);
  checkBalance(arm);
  return arm;
}

function step(arm,reverse=false) {
  if (!reverse) for (const [a,b] of links) {
    const {before,term}=arm.field.compare(kernel,'repair',arm.stocks,a,b,0);
    assert.deepEqual([term.left,term.right,term.amplitudeHalves,term.coin,term.changeThirds],[...before,2,null,0]);
  }
  arm.field.step(h,reverse); checkBalance(arm);
}

function geometryDifference(left,right) {
  const sub=(x,y)=>rational(x.n*y.d-y.n*x.d,x.d*y.d);
  const electric=links.map(([a,b])=>sub(left.field.read(a,b),right.field.read(a,b)));
  const magnetic=sub(left.field.faces.values().next().value.magnetic,right.field.faces.values().next().value.magnetic);
  return {electric:electric.map(showFraction),magnetic:showFraction(magnetic),
    differingRimEdges:electric.slice(0,6).filter(x=>x.n!==0n).length,
    endpointLinkDifferences:electric.slice(6).filter(x=>x.n!==0n).length};
}

function audit(source,wait,undo=false) {
  const left=birth(source,4), right=birth(source,5);
  for(let t=0;t<wait;t++) {step(left); step(right);}
  if(undo) for(let t=0;t<wait;t++) {step(left,true);step(right,true);}
  // The source-local G is the actual charge-carrying booked swap. Its
  // coherent parity measurement plus postselection is an extra instrument.
  const beforeSwap=geometryDifference(left,right);
  assert(!owners.every(x=>left.stocks.get(x)===right.stocks.get(x)));
  right.field.compare(kernel,'exchange',right.stocks,...source,0);
  checkBalance(right); assert.deepEqual(left.stocks,right.stocks);
  const afterSwap=geometryDifference(left,right);
  const distinct=afterSwap.magnetic!=='0' || afterSwap.electric.some(v=>v!=='0');
  // Given a coin, the two native amplitudes are +1/√2, -1/√2. For the
  // eraser's + parity followed by upper-left, each path has amplitude 1/√8.
  const cases=[-1,1].map(sign=>({source:sign===-1?'native_singlet':'supplied_phase_reversal',
    X_opposite_with_original_source_link:distinct?'1/2':sign===-1?'1':'0',
    eraser_herald_probability:showFraction(rational(distinct?2:(1+sign)**2,8)),
    conditional_whole_face_X_plus:distinct?showFraction(rational(1+sign,2)):null}));
  const lags=[];
  if (distinct) {
    for(let lag=0;lag<=4;lag++) {
      const delta=geometryDifference(left,right);
      assert.equal(delta.differingRimEdges,6); assert.equal(delta.endpointLinkDifferences,0);
      assert.notEqual(delta.magnetic,'0');
      lags.push({lag,remoteElectricDifferenceThirds:delta.electric[3],faceMagneticDifference:delta.magnetic,
        differingRimEdges:delta.differingRimEdges,
        one_remote_seam_phase_contrast:'0',transported_whole_face_phase_contrast:'1'});
      if(lag<4) {step(left);step(right);assert.deepEqual(left.stocks,right.stocks);}
    }
  }
  return {source:source.map(Number),wait,undo_field_before_read:undo,beforeSwap,afterSwap,
    no_eraser_contrast_for_any_field_only_read:'0',cases,lags};
}
const result={sourceRun:JSON.parse(packet).run,sourceCameraSHA256:sha(packet),wasmSHA256:sha(wasm),
  fieldSHA256:sha(read('electric-field.js')),
  coherent_lift:'Free electric steps permute sharp words with common phase. Fresh ideal analyzers, no copies of paths or electric branches.',
  time:'Counts of h=1/3 face updates; no physical clock or spatial scale in this preparation.',
  compared_edges:links.map(pair=>pair.map(Number)),
  panels:sources.flatMap(s=>[audit(s,0),audit(s,1),audit(s,1,true)])};
assert.equal(result.panels[1].cases[0].eraser_herald_probability,'0');
const moving=result.panels[4];
assert.deepEqual(moving.cases.map(c=>c.eraser_herald_probability),['1/4','1/4']);
assert.deepEqual(moving.cases.map(c=>c.conditional_whole_face_X_plus),['0','1']);
assert.deepEqual([moving.lags[0].faceMagneticDifference,moving.lags[0].remoteElectricDifferenceThirds],['-1','-1/3']);
assert.equal(result.panels[5].cases[0].X_opposite_with_original_source_link,'1');
const report=JSON.stringify(result,null,2)+'\n';
if(process.argv.includes('--verify')) {
  assert.equal(readFileSync(new URL('weak-pair-transport.json',import.meta.url),'utf8'),report);
  console.log('Verified six Level 202 source controls, two source phases and five post-eraser lags.');
} else process.stdout.write(report);
