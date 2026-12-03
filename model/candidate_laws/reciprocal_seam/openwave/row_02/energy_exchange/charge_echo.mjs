import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
const root=resolve(process.argv[2]??'../large-defect-collider','docs/LSS');
const {ElectricField,materialTerms,rational,showFraction}=await import(pathToFileURL(resolve(root,'electric-field.js')));
const read=x=>readFileSync(resolve(root,x)),sha=x=>createHash('sha256').update(x).digest('hex');
const wasm=read('engine/lss.wasm'), kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const raw=read('data/player-electric/face.json');
const cameraSha=sha(raw);
assert.equal(cameraSha,'b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4');
assert.equal(cameraSha,JSON.parse(read('data/player-electric/manifest.json')).cameras.face.sha256);
const packet=JSON.parse(raw), rows=new Map(packet.nodes.map(r=>[r[0],r]));
assert.equal(packet.run,'level202-r3000');
const transpose=w=>(w&240)|((w&3)<<2)|((w>>2)&3);
const enrolled=[];
for(const r of rows.values()) for(let i=0;i<3;++i) {
  const a=r[0],b=r[4][i], peer=rows.get(b),j=r[5][i],word=r[6][i];
  if(!peer||a>=b||word>>4===3) continue;
  assert.equal(peer[4][j],a);
  assert.equal(peer[5][j],i);
  assert.equal(peer[6][j],transpose(word));
  assert.equal(peer[7][j],r[7][i]);
  assert.equal(peer[8][j]+r[8][i],0);
  enrolled.push({a,b,rank:r[7][i],strict:word>>4===1,outward:r[8][i]});
}
const source=enrolled.find(g=>g.a===1597173417&&g.b===1597173422);
assert(source.strict&&source.rank===20&&source.outward===-3);
const born=materialTerms(kernel,'repair',0,6).filter(x=>x.changeThirds===source.outward);
assert(born.every(t=>t.left===5&&t.right===4));
assert.equal(born.reduce((s,t)=>s+t.amplitudeHalves**2,0),2);
const s=source.a, forbidden=source.b;
const edges=enrolled.filter(g=>g.a!==forbidden&&g.b!==forbidden).map(g=>[g.a,g.b]);
const graph=new Map();
for(const [a,b] of edges){
  if(!graph.has(a)) graph.set(a,[]);
  if(!graph.has(b)) graph.set(b,[]);
  graph.get(a).push(b);graph.get(b).push(a);
}
for(const v of graph.values()) v.sort((x,y)=>x-y);
assert.equal(graph.get(s).length,2);
const [a,b]=graph.get(s);
const previous=new Map([[a,null],[s,null]]), queue=[a];
for(let i=0;i<queue.length && !previous.has(b);++i)
  for(const v of graph.get(queue[i]))
    if(!previous.has(v)){previous.set(v,queue[i]);queue.push(v);}
const tail=[];
for(let i=b;i!==null;i=previous.get(i)) tail.push(i);
const rim=[s,...tail.reverse()];
const n=rim.length;assert(n%2===0);
const oriented=rim.map((v,i)=>[v,rim[(i+1)%n]]);
const [p,q]=[rim.slice(0,n/2+1),[s,...rim.slice(n/2).reverse()]];
assert.equal(p.at(-1),q.at(-1));assert.equal(p.length,q.length);
const all=new Map();
for(const {a,b} of enrolled) {
  if(!all.has(a)) all.set(a,[]);
  if(!all.has(b)) all.set(b,[]);
  all.get(a).push(b);all.get(b).push(a);
}
// Attach three held color references through enrolled edges leaving the ring.
const support=[], refPath=[s,forbidden], seen=new Set([...rim,forbidden]);
for(let i=0;i<3;++i){
  const x=refPath.at(-1), y=all.get(x).filter(v=>!seen.has(v)).sort((a,b)=>a-b)[0];
  assert(y);seen.add(y);support.push(y);refPath.push(y);
}
const refEdges=refPath.slice(0,-1).map((v,i)=>[v,refPath[i+1]]);
const init=[-3,-3,-2,-1].map((v,i)=>[...refEdges[i],rational(v)]);
const E=field=>oriented.map(([a,b])=>field.read(a,b));
const readings=xs=>xs.map(showFraction);
function branch(tag,route,fieldSteps=new Map()){
  const charged=tag===5, field=new ElectricField(charged?[...oriented,...refEdges]:oriented,[rim],charged?init:[]);
  const stocks=new Map(rim.map(v=>[BigInt(v),v===s?tag:0]));
  if(charged) for(const v of refPath.slice(1)) stocks.set(BigInt(v),support.includes(v)?1:4);
  const q=[0,1,1,1,0,-3,-3];
  for(const [owner,stock] of stocks) assert.equal(showFraction(field.enclosed([owner])),String(q[stock]));

  for(let j=0;j<route.length;++j) {
    for(const inverse of fieldSteps.get(j)??[]) field.step(rational(1,3),inverse);
    if(j+1===route.length) break;
    const a=route[j], b=route[j+1];
    const read=field.compare(kernel,'exchange',stocks,a,b,0);
    assert.equal(read.term.amplitudeHalves,2);
  }
  for(const [owner,stock] of stocks) assert.equal(showFraction(field.enclosed([owner])),String(q[stock]));
  return {field,stocks};
}
const out1=branch(5,p),out2=branch(5,q);
assert.deepEqual([...out1.stocks],[...out2.stocks]);
const first=E(out1.field),second=E(out2.field);
const delta=readings(first.map((x,i)=>rational(x.n*second[i].d-second[i].n*x.d,x.d*second[i].d)));
assert(delta.every(x=>x==='3'));
for(const v of rim) assert.deepEqual(out1.field.enclosed([v]),out2.field.enclosed([v]));
const neutral1=branch(4,p),neutral2=branch(4,q);
assert.deepEqual(readings(E(neutral1.field)),readings(E(neutral2.field)));
const excursionRoute=[...p,...p.slice(0,-1).reverse()];
const rest=branch(5,[s]),echo=branch(5,excursionRoute);
assert.deepEqual([...rest.stocks],[...echo.stocks]);
assert.deepEqual(readings(E(rest.field)),readings(E(echo.field)));
const detour=[s,p[1],s,...p.slice(1)],outback=branch(5,detour);
assert.deepEqual([...out1.stocks],[...outback.stocks]);
assert.deepEqual(readings(E(out1.field)),readings(E(outback.field)));
const magnetic=field=>Array.from(field.faces.values(),word=>showFraction(word.magnetic));
const fieldWord=field=>[...readings(E(field)),...magnetic(field)];
const completeFieldWord=field=>[...fieldWord(field),...(field.seams.size===oriented.length?[]:
  refEdges.map(edge=>showFraction(field.read(...edge))))];
const restOneFieldStep=branch(5,[s],new Map([[0,[false]]]));
const echoOneFieldStep=branch(5,excursionRoute,new Map([[p.length-1,[false]]]));
const echoundo=branch(5,excursionRoute,new Map([[p.length-1,[false,true]]]));
assert.deepEqual([...restOneFieldStep.stocks],[...echoOneFieldStep.stocks]);
for(const v of rim) assert.deepEqual(restOneFieldStep.field.enclosed([v]),echoOneFieldStep.field.enclosed([v]));
assert.deepEqual(fieldWord(restOneFieldStep.field),['0','0','0','0','0','0','0']);
assert.deepEqual(fieldWord(echoOneFieldStep.field),['-1','-1','-1','-1','-1','-1','-3']);
assert.deepEqual(fieldWord(echoundo.field),fieldWord(rest.field));
function terminalPointers(a,b,copyPathBit=false){
  assert.deepEqual([...a.stocks],[...b.stocks]);
  const overlap=JSON.stringify(completeFieldWord(a.field))===JSON.stringify(completeFieldWord(b.field))&&!copyPathBit?1:0;
  const relativePhases=[['0',1,0],['+pi/2',0,1],['-pi/2',0,-1],['pi',-1,0]];
  return relativePhases.map(([phase,re,im])=>[phase,(1+overlap*re)/2,(1+overlap*im)/2]);
}
function forwardTimeline(moves){
  const route=[s],steps=new Map();
  let current=0;
  for(const hops of moves){
    for(let i=0;i<Math.abs(hops);++i){
      current=(current+Math.sign(hops)+rim.length)%rim.length;
      route.push(rim[current]);
    }
    steps.set(route.length-1,[...(steps.get(route.length-1)??[]),false]);
  }
  return branch(5,route,steps);
}
const motionA=[2,-2,2,-2,2,-2], motionB=[-1,2,-1,1,-2,1];
assert.equal(motionA.reduce((s,u)=>s+u,0),0);
assert.equal(motionB.reduce((s,u)=>s+u,0),0);
const timelineA=forwardTimeline(motionA),timelineB=forwardTimeline(motionB);
assert.deepEqual([...timelineA.stocks],[...timelineB.stocks]);
assert.deepEqual([...timelineA.stocks],[...rest.stocks]);
assert.deepEqual(completeFieldWord(timelineA.field),completeFieldWord(timelineB.field));
const timelineAPrefix=forwardTimeline(motionA.slice(0,-1));
const timelineBPrefix=forwardTimeline(motionB.slice(0,-1));
assert.notDeepEqual(fieldWord(timelineAPrefix.field),fieldWord(timelineBPrefix.field));
const compactA=[-2,2,0,-2,2], compactB=[1,-2,0,2,-1];
const shortA=forwardTimeline(compactA), shortB=forwardTimeline(compactB);
assert.deepEqual([...shortA.stocks],[...shortB.stocks]);
assert.deepEqual([...shortA.stocks],[...rest.stocks]);
assert.deepEqual(completeFieldWord(shortA.field),completeFieldWord(shortB.field));
assert.deepEqual(fieldWord(shortA.field),['26/243','26/243','26/243','26/243','26/243','26/243','-88/81']);
console.log(JSON.stringify({
 cameraSha,wasmSha:sha(wasm), source:s, excludedNeutralPartner:forbidden, birthRank:source.rank,
 rim, compensatingColorPorts:support, destination:p.at(-1), leftHops:p.length-1,rightHops:q.length-1,
 sameFinalMatter:true, sameAllSingletonCuts:true,
 clockwiseElectricThirds:readings(first),counterClockwiseElectricThirds:readings(second), electricDifferenceThirds:delta,
 sharpFluxMatterOnlyBranchOverlap:0, chargeZeroControlBranchOverlap:1,
 restVersusReversedExcursionRecordEquality:true, excursionHops:2*(p.length-1),
 straightVersusDetourRecordEquality:true, extraHops:2,
 oneInterleavedFieldStep:{restWord:fieldWord(restOneFieldStep.field),excursionWord:fieldWord(echoOneFieldStep.field),singleStationCutsStillEqual:true},
 forwardFieldClockMatchedExcursions:{
  motions:[motionA,motionB],commonForwardTicks:6,
  traveledLinks:[motionA.reduce((n,u)=>n+Math.abs(u),0),motionB.reduce((n,u)=>n+Math.abs(u),0)],
  commonFinalMatterOwner:s,finalElectricAndMagneticBoth:fieldWord(timelineA.field),
  heldReferenceFluxThirds:completeFieldWord(timelineA.field).slice(n+1),
  penultimateFieldWords:[fieldWord(timelineAPrefix.field),fieldWord(timelineBPrefix.field)],
  terminalPointers:terminalPointers(timelineA,timelineB),
  plantedPathBit:terminalPointers(timelineA,timelineB,true),
  note:'Two opposed current calendars with at most two hops per forward field tick; no field time reversal. The duration/metric and proper-time dependence of the stock phase are not calibrated. The identical terminal field words do not erase a recorded current or controller trace.'},
 fiveTickEcho:{
   motions:[compactA,compactB],commonForwardTicks:5,traveledLinks:[8,6],commonFinalMatterOwner:s,
   finalElectricAndMagneticBoth:fieldWord(shortA.field),terminalPointers:terminalPointers(shortA,shortB)},
 conditionalTerminalPointers:{columns:['supplied_control_phase','X_plus_probability','Y_plus_probability'],
  chargedClockwiseVersusCounterClockwise:terminalPointers(out1,out2),
  neutralControl:terminalPointers(neutral1,neutral2),
  chargedRestVersusExcursion:terminalPointers(rest,echo),
  chargedRestVersusExcursionWithPlantedPathBit:terminalPointers(rest,echo,true),
  chargedRestVersusExcursionWithOneFieldStep:terminalPointers(restOneFieldStep,echoOneFieldStep),
  chargedRestVersusExcursionWithFieldStepReversed:terminalPointers(rest,echoundo)},
 NOTE:'Charged comparison branches have balanced Gauss flux with three held colour references; baseline paths have no interleaved field step; a separate pointer control compares one step at the turn and its inverse. Counterfactual scheduled fresh stock preparations and coherent arm control; the archived rank-20 birth and enrolled graph only certify source selection and wiring. Final field equality removes this field which-way record if all other which-way records are coherently erased in a supplied common arm instrument; it does not assert native phase accumulation or proper time.'
},null,2));
