// Separate the conserved elementary writes from subsequent propagation of the field.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2]);
const {chart,sites,engine} = JSON.parse(readFileSync(0,'utf8'));
const names = ['sphere-field.js','electric-field.js','native-settlement.js',
  'native-preparation.js','whole-sphere.js','sphere-frame.js','causal-set.js',
  'sphere-geometry.js','engine/lss.wasm'];
const hash = createHash('sha256');
for(const name of names) hash.update(name).update('\0').update(readFileSync(resolve(base,name)));
assert.equal(hash.digest('hex'),engine);
const {SphereField}=await import(pathToFileURL(resolve(base,names[0])));
const {ElectricField,materialTerms,rational:r,showFraction:show}=await import(pathToFileURL(resolve(base,names[1])));
const kernel=(await WebAssembly.instantiate(readFileSync(resolve(base,names.at(-1))))).instance.exports;
const [A,H,B]=sites.map(BigInt);
const links=[[A,H],[A,B]];
const sub=(x,y)=>r(x.n*y.d-y.n*x.d,x.d*y.d);
const neg=x=>r(-x.n,x.d);
const sum=(x,y)=>sub(x,neg(y));
const step=r(1,3);
const detector=2;
const reversed={...chart,left:[...chart.left],right:[...chart.right]};
[reversed.left[detector],reversed.right[detector]]=[chart.right[detector],chart.left[detector]];

function pulse(writes,reverse,background,packed=false){
  const wave=new SphereField(reverse?reversed:chart);
  if(background) wave.kickSeam(0,r(5,7)).kickSeam(detector,r(reverse?-2:2,5)).kickFace(1,r(-7,3));
  const idle=wave.clone();
  const trace=[];
  for(const [i,w] of writes.entries()){
    wave.kickSeam(i===0?0:1,w);
    if(packed && i===0) continue;
    wave.step(step);
    idle.step(step);
    trace.push(sub(wave.seam(detector),idle.seam(detector)));
  }
  return trace;
}

function measure(writes){
  const expected=pulse(writes,false,false);
  for(const background of [false,true]){
    assert.deepEqual(pulse(writes,false,background),expected);
    assert.deepEqual(pulse(writes,true,background),expected.map(neg));
  }
  const joint=pulse(writes.slice(0,2),false,true,true)[0];
  assert.deepEqual(pulse(writes.slice(0,2),true,true,true)[0],neg(joint));
  return {writes:writes.map(show),beforeWait:show(joint),timed:expected.map(show)};
}

const strict=materialTerms(kernel,'repair',6,0);
assert.equal(strict.length,4);
function native(plan,j=0){
  const bank=new Map([[A,6],[H,0],[B,0]]);
  const ledger=new ElectricField(links);
  let probability=1;
  const snapshots=[];
  const writes=plan.map((op,t)=>{
    const [a,b]=links[t===0?0:1];
    const record=ledger.compare(kernel,op,bank,a,b,t===0?j:0);
    assert.deepEqual(record.peer,neg(record.outward));
    probability*=record.term.amplitudeHalves**2/4;
    snapshots.push([...bank.values()]);
    return sub(record.outward,record.prior);
  });
  const returns=plan[2]==='exchange';
  if(returns) assert.deepEqual(snapshots[2],snapshots[0]);
  return {...measure(writes),snapshots,probability};
}
const arms={
  blank:native(['withhold','withhold','withhold']),
  parentAH:native(['exchange','withhold','withhold']),
  parentOut:native(['withhold','exchange','withhold']),
  parentAB:native(['withhold','exchange','exchange']),
  orders:strict.map((t,j)=>({coin:t.coin,...native(['repair','exchange','exchange'],j)})),
};
assert.equal(arms.orders.reduce((s,w)=>s+w.probability,0),1);
const controls={};
// Comparison dictionaries change only the electric shifts. All use the same two orientations.
for(const [name,u,l] of [['half',r(3,2),r(3,2)],['quarter',r(3,4),r(9,4)],['overshoot',r(-3,2),r(9,2)]]){
  assert.deepEqual(sum(u,l),r(3));
  controls[name]=strict.map(t=>{
    const [x,y]=t.left===4?[l,u]:[u,l];
    assert.deepEqual(new Set([t.left,t.right]),new Set([4,5]));
    return measure([x,y,neg(y)]);
  });
}
controls.changedTotal=measure([r(1),r(4),r(-4)]);
controls.noReturn=native(['repair','exchange','withhold'],strict.findIndex(t=>t.left===5));
// Independent impulse basis for linear timing. These are sensitivity checks.
const basis=[0,1,2].map(k=>measure([0,1,2].map(j=>r(Number(j===k)))));
console.log(JSON.stringify({arms,controls,basis}));
