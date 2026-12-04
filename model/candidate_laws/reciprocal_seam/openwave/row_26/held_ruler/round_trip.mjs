import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {ElectricField,materialTerms,rational,showFraction} from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const file = path=>readFileSync(new URL(path, import.meta.url));
const source=JSON.parse(file('../../row_19/two-collar-source.json'));
const completion=JSON.parse(file('../causal_stationarity/aperture.json'));
const wasm=file('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm');
const digest=x=>createHash('sha256').update(x).digest('hex');
assert.equal(digest(wasm),source.wasmSha256);
assert.equal(completion.runManifestSha256,source.runManifestSha256);
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const owners=source.ownerOffsetsInOrder.map(BigInt), rim=owners.slice(0,6);
const edges=source.seamOffsetsInOrder.map(e=>e.map(BigInt));
const signed=source.identicalReadingsAtRelease.signedSeams;
const stock=source.identicalReadingsAtRelease.stockReadings;
const sourceEdges=source.sourceGateways.map(({a,b})=>[BigInt(a),BigInt(b)]);
const home=rim[2], far=rim[5];
const q=x=>rational(...String(x).split('/').map(BigInt));
const sub=(a,b)=>rational(a.n*b.d-b.n*a.d,a.d*b.d);
const field=()=>new ElectricField(edges,[rim],edges.map(([a,b],i)=>[a,b,q(signed[i])]));
const material=()=>new Map(owners.map((a,i)=>[a,stock[i]]));
function verifyCuts(f,m){
  for(const a of owners) assert.deepEqual(f.enclosed([a]),q(kernel.electric_charge_thirds(m.get(a))));
}

function fromWords({word,completionCoins}){
  const f=field(),m=material();
  const selection=sourceEdges.map(([a,b],i)=>{
    const pair=word[i]>0?[6,0]:[0,6];
    m.set(a,pair[0]);m.set(b,pair[1]);
    const ts=materialTerms(kernel,'repair',...pair);
    const which=ts.findIndex(t=>t.left===4&&t.right===5&&t.coin===completionCoins[i]);
    assert(which>=0);
    f.write(a,b,sub(f.read(a,b),q(ts[which].changeThirds)));
    return which;
  });
  verifyCuts(f,m);
  sourceEdges.forEach(([a,b],i)=>{
    const r=f.compare(kernel,'repair',m,a,b,selection[i]);
    assert.equal(r.term.collar,word[i]);assert.equal(r.term.coin,completionCoins[i]);
  });
  verifyCuts(f,m);
  return {f,m};
}

function replay(f,m,route,wait){
  const outward=route.slice(0,-1).map((a,i)=>[a,route[i+1]]);
  assert.equal(m.get(home),5);
  const receipts=[];
  function transfer(a,b){
    // The lower weak tag is the only stock 5 on this rim in the initial arm.
    // Every compared pulse exchanges it with a different native label.
    assert.equal(m.get(a),5);assert.notEqual(m.get(b),5);
    const {term,prior,outward,peer}=f.compare(kernel,'exchange',m,a,b,0);
    assert.equal(term.right,5);assert.notEqual(m.get(a),5);
    assert.deepEqual(peer,rational(-outward.n,outward.d));
    verifyCuts(f,m);
    receipts.push({sender:Number(a),receiver:Number(b),senderStock:m.get(a),receiverStock:m.get(b),
      senderSeamBefore:showFraction(prior),senderSeamAfter:showFraction(outward),receiverSeamAfter:showFraction(peer)});
  }
  outward.forEach(([a,b])=>transfer(a,b));
  const reflect={receiver:Number(route.at(-1)),foundTag:m.get(route.at(-1)),addedLocalHoldExposures:wait};
  outward.toReversed().forEach(([a,b])=>transfer(b,a));
  assert.deepEqual(edges.map(([a,b])=>showFraction(f.read(a,b))),signed);
  assert.deepEqual(owners.map(a=>m.get(a)),stock);
  return {launchOwner:Number(home),reflection:reflect,returnOwner:Number(home),
    coBookedExposures:receipts.length+wait,receipts};
}
const forward=[home,rim[3],rim[4],far];
const backward=[home,rim[1],rim[0],far];
const menus=[
  {id:'ordinaryOneHop',route:forward.slice(0,2),wait:0},
  {id:'heldOrdinaryTwoHop',route:forward.slice(0,3),wait:0},
  {id:'outAndBackForward',route:forward,wait:0},
  {id:'outAndBackReverse',route:backward,wait:0},
  {id:'addedReflectorHold',route:forward,wait:1},
];
const ordinary=menus.slice(0,2).map(({id,route,wait})=>({id,...replay(field(),material(),route,wait)}));
const all=[];let baseline;
for(const s of completion.matchingReads){
  const result=menus.slice(2).map(({id,route,wait})=>{
    const {f,m}=fromWords(s);
    return {id,...replay(f,m,route,wait)};
  });
  if(!baseline) baseline=result;
  else assert.deepEqual(result,baseline);
  all.push({word:s.word,completionCoins:s.completionCoins,returnReceiptSha256:digest(JSON.stringify(result))});
}
assert.equal(all.length,16);
const out={release:source.release,run:source.run,runManifestSha256:source.runManifestSha256,
  sourceReceiptSha256:digest(file('../../row_19/two-collar-source.json')),
  completionReceiptSha256:digest(file('../causal_stationarity/aperture.json')),
  wasmSha256:digest(wasm),ordinary,lookedUpReturnReadings:baseline,all,
  interpretation:'The hand exposure is a commissioned operation, not time inferred from the field scheduler or calibrated proper time.'};
const text=JSON.stringify(out,null,2)+'\n';
if(process.argv.includes('--verify')){
  assert.equal(text,file('round-trip.json').toString());
  console.log('Verified 16 full same-tag return receipts, the ordinary controls and held reflector control.');
}else process.stdout.write(text);
