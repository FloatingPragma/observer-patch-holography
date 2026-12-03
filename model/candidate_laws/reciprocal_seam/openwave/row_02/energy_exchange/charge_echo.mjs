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
const chargeThirds=[0,1,1,1,0,-3,-3];
function checkGauss(field,stocks){
  for(const [owner,stock] of stocks)
    assert.equal(showFraction(field.enclosed([owner])),String(chargeThirds[stock]));
}
function branch(tag,route,fieldSteps=new Map(),withQuietReadouts=false,onFieldStep=()=>{}){
  const charged=tag===5, field=new ElectricField(charged?[...oriented,...refEdges]:oriented,[rim],charged?init:[]);
  const stocks=new Map(rim.map(v=>[BigInt(v),v===s?tag:0]));
  if(charged) for(const v of refPath.slice(1)) stocks.set(BigInt(v),support.includes(v)?1:4);
  return replayRoute(tag,route,fieldSteps,withQuietReadouts,onFieldStep,field,stocks);
}

function replayRoute(tag,route,fieldSteps,withQuietReadouts,onFieldStep,field,stocks){
  checkGauss(field,stocks);

  let amplitude=1, quietReadouts=0, faceSteps=0, exchanges=0;
  for(let j=0;j<route.length;++j) {
    for(const inverse of fieldSteps.get(j)??[]) {
      if(withQuietReadouts){
        const owner=route[j], next=rim[(rim.indexOf(owner)+1)%rim.length];
        const quiet=field.compare(kernel,'repair',stocks,owner,next,0);
        assert.deepEqual(quiet.before,[tag,0]);
        assert.deepEqual([quiet.term.left,quiet.term.right],quiet.before);
        assert.equal(quiet.term.changeThirds,0);
        assert.equal(quiet.term.coin,null);
        assert.equal(quiet.term.collar,null);
        assert.deepEqual(quiet.prior,quiet.outward);
        assert.equal(quiet.term.amplitudeHalves,2);
        amplitude*=quiet.term.amplitudeHalves/2;
        quietReadouts++;
      }
      field.step(rational(1,3),inverse);
      onFieldStep(field);
      faceSteps++;
    }
    if(j+1===route.length) break;
    const a=route[j], b=route[j+1];
    const read=field.compare(kernel,'exchange',stocks,a,b,0);
    assert.deepEqual([read.term.left,read.term.right],[0,tag]);
    assert.equal(read.term.amplitudeHalves,2);
    amplitude*=read.term.amplitudeHalves/2;
    exchanges++;
  }
  checkGauss(field,stocks);
  return {field,stocks,amplitude,quietReadouts,faceSteps,exchanges};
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
function routeSchedule(moves){
  const route=[s],steps=new Map();
  let current=0;
  for(const hops of moves){
    for(let i=0;i<Math.abs(hops);++i){
      current=(current+Math.sign(hops)+rim.length)%rim.length;
      route.push(rim[current]);
    }
    steps.set(route.length-1,[...(steps.get(route.length-1)??[]),false]);
  }
  return {route,steps};
}
function forwardTimeline(moves,withQuietReadouts=false,onFieldStep){
  const {route,steps}=routeSchedule(moves);
  return branch(5,route,steps,withQuietReadouts,onFieldStep);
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
const echoReceipt = {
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
};

function observerRecord(a,b,control=[1,0],copyRoute=false){
  assert.deepEqual([...a.stocks],[...b.stocks]);
  const fieldMatches=JSON.stringify(completeFieldWord(a.field))===JSON.stringify(completeFieldWord(b.field));
  const overlap=fieldMatches&&!copyRoute?a.amplitude*b.amplitude:0;
  return {
    fieldMatches,
    apertureOwner:s,
    apertureChargeThirds:showFraction(a.field.enclosed([s])),
    bookedExchanges:[a.exchanges,b.exchanges],
    ordinaryQuietComparisons:[a.quietReadouts,b.quietReadouts],
    fieldSteps:[a.faceSteps,b.faceSteps],
    signedMaterialAmplitude:[a.amplitude,b.amplitude],
    idealReunionPositiveProbabilities:control.map(value=>(1+overlap*value)/2)
  };
}

function phaseControl(quarterTurns){
  assert(Number.isInteger(quarterTurns));
  const quadrants=[[1,0],[0,1],[-1,0],[0,-1]];
  return quadrants[((quarterTurns%4)+4)%4].map(value=>(1+value)/2);
}

function phaseReadout(){
  function read(a,b,control,copyRoute){
    return observerRecord(forwardTimeline(a,true),forwardTimeline(b,true),control,copyRoute);
  }
  const runs=[1,2,3].map(repeats=>{
    const a=Array.from({length:repeats},()=>compactA).flat();
    const b=Array.from({length:repeats},()=>compactB).flat();
    const result=read(a,b);
    assert.equal(result.fieldMatches,true);
    assert.deepEqual(result.fieldSteps,[5*repeats,5*repeats]);
    assert.deepEqual(result.ordinaryQuietComparisons,result.fieldSteps);
    assert.deepEqual(result.bookedExchanges,[8*repeats,6*repeats]);
    assert.deepEqual(result.idealReunionPositiveProbabilities,[1,0.5]);
    return result;
  });
  const sameCountDifferentOrder=read([...compactA,...compactB],[...compactB,...compactA]);
  const sameSchedule=read(compactA,compactA);
  const quarterPhaseControl=read(compactA,compactB,[0,1]);
  const copiedRoute=read(compactA,compactB,[0,1],true);
  const unequalFields=observerRecord(out1,out2,[0,1]);
  // An assigned pi/4 phase per booking gives a competing explanation for
  // phase multiplication across repeats, using the same sharp archive words.
  const bookingPhaseControl=runs.map(record=>{
    const excess=record.bookedExchanges[0]-record.bookedExchanges[1];
    return phaseControl(excess/2);
  });
  for(const record of [...runs,sameCountDifferentOrder,sameSchedule,quarterPhaseControl,copiedRoute]){
    assert.equal(record.apertureChargeThirds,'-3');
    assert.equal(record.fieldMatches,true);
  }
  assert.deepEqual(sameCountDifferentOrder.bookedExchanges,[14,14]);
  assert.deepEqual(sameCountDifferentOrder.idealReunionPositiveProbabilities,[1,0.5]);
  assert.deepEqual(sameSchedule.idealReunionPositiveProbabilities,[1,0.5]);
  assert.deepEqual(quarterPhaseControl.idealReunionPositiveProbabilities,[0.5,1]);
  assert.deepEqual(copiedRoute.idealReunionPositiveProbabilities,[0.5,0.5]);
  assert.equal(unequalFields.fieldMatches,false);
  assert.deepEqual(unequalFields.idealReunionPositiveProbabilities,[0.5,0.5]);
  assert.deepEqual(bookingPhaseControl,[[0.5,1],[0,0.5],[0.5,0]]);
  return {
    release:packet.release,
    run:packet.run,
    cameraSha,wasmSha:sha(wasm),
    sourceOffsets:[s,forbidden],
    sourceServiceRank:source.rank,
    rimOffsets:rim,
    executedReadout:'Native signed material coefficients and exact field records on separately replayed arms.',
    interferenceModel:'Ideal coherent selector and reunion effects, with a phase-free field lift and the declared route-record controls.',
    repeatedFiveTickEcho:runs,
    controls:{sameSchedule,sameCountDifferentOrder,quarterPhaseControl,copiedRoute,unequalFields,bookingPhaseControl},
    elapsedTimeRecord:null,
    restEnergyAnchor:null
  };
}

// Use a separate physical aperture in the authenticated camera. Its field
// clock receives no material booking and shares no site with the charged arm.
function referenceFace(){
  const blocked=new Set([...rim,...refPath]);
  const queue=[...rim], visited=new Set(queue);
  function closeHexagon(path){
    if(path.length===6) return all.get(path.at(-1)).includes(path[0])?path:null;
    for(const neighbor of all.get(path.at(-1))) {
      if(blocked.has(neighbor)||path.includes(neighbor)) continue;
      const closed=closeHexagon([...path,neighbor]);
      if(closed) return closed;
    }
    return null;
  }
  for(let i=0;i<queue.length;++i){
    const v=queue[i];
    if(!blocked.has(v)){
      const face=closeHexagon([v]);
      if(face) return face;
    }
    for(const neighbor of all.get(v)) {
      if(visited.has(neighbor)) continue;
      visited.add(neighbor);
      queue.push(neighbor);
    }
  }
  throw new Error('No disjoint reference face in the authenticated camera');
}

function referenceReader(){
  // At each step e'=(e+b)/3 and b'=b-2e on a uniformly oriented six-seam clock.
  // Decode the two recorded rational words independently of the route calendar.
  const epochs=new Map();
  let e=1n,b=0n,denominator=1n;
  for(let tick=0;tick<=24;++tick){
    const word=[showFraction(rational(e,denominator)),showFraction(rational(b,denominator))];
    assert(!epochs.has(word.join(',')));
    epochs.set(word.join(','),tick);
    [e,b,denominator]=[e+b,3n*b-6n*e,3n*denominator];
  }
  return function read(word){
    const tick=epochs.get(word.join(','));
    assert(Number.isInteger(tick),'Field clock word does not match its calibration');
    return tick;
  };
}

function rimRangingControl(){
  const difference=(a,b)=>showFraction(rational(a.n*b.d-b.n*a.d,a.d*b.d));
  return oriented.map((edge,source)=>{
    const heldRoute=rim.slice(0,source+1), movedRoute=[...heldRoute,edge[1]];
    const held=branch(5,heldRoute,new Map([[source,[false]]]));
    const moved=branch(5,movedRoute,new Map([[source+1,[false]]]));
    const heldElectric=E(held.field);
    const electric=E(moved.field).map((value,i)=>difference(value,heldElectric[i]));
    const face=field=>field.faces.values().next().value.magnetic;
    const magneticDifference=difference(face(moved.field),face(held.field));
    assert.equal(electric[source],'8/3');
    assert(electric.every((value,i)=>i===source||value==='-1/3'));
    assert.equal(magneticDifference,'-1');
    return {sourceSeam:edge,firstStepElectricDifference:electric,firstStepMagneticDifference:magneticDifference};
  });
}

function parkedClock(face){
  const clockEdges=face.map((owner,i)=>[owner,face[(i+1)%face.length]]);
  const readReference=referenceReader();
  const clock=new ElectricField(clockEdges,[face],clockEdges.map(edge=>[...edge,rational(1)]));
  const word=()=>[showFraction(clock.read(...clockEdges[0])),...magnetic(clock)];
  const begin=word();
  return {
    step:()=>clock.step(rational(1,3)),
    records:()=>{
      const end=word();
      return {begin,end,elapsed:readReference(end)-readReference(begin)};
    }
  };
}

function timedRoutes(){
  const face=referenceFace();
  function replay(calendar,dwell,withheldReferenceStep=false){
    const clock=parkedClock(face);
    let callbacks=0;
    const arm=forwardTimeline([...Array(dwell).fill(0),...calendar],true,routeField=>{
      if(callbacks<dwell){
        assert(fieldWord(routeField).every(value=>value==='0'));
        assert.equal(showFraction(routeField.enclosed([s])),'-3');
      }
      if(!withheldReferenceStep||callbacks!==0) clock.step();
      callbacks++;
    });
    return {arm,referenceRecords:clock.records()};
  }
  function compare(first,second){
    const result=observerRecord(first.arm,second.arm);
    assert.equal(result.fieldMatches,true);
    assert.equal(result.apertureChargeThirds,'-3');
    assert.deepEqual(result.signedMaterialAmplitude,[1,1]);
    return {
      ...result,
      armClockRecords:[first.referenceRecords,second.referenceRecords],
      clockDifference:first.referenceRecords.elapsed-second.referenceRecords.elapsed,
      bookingDifference:first.arm.exchanges-second.arm.exchanges
    };
  }
  const a=replay(compactA,0),b=replay(compactB,0);
  const delayedA=replay(compactA,5),heldOutA=replay(compactA,10);
  const panels={
    fixedBookings:compare(delayedA,a),
    matchedClock:compare(a,b),
    crossed:compare(delayedA,b),
    heldOut:compare(heldOutA,b),
    reversed:compare(a,delayedA)
  };
  assert.deepEqual(Object.values(panels).map(p=>[p.clockDifference,p.bookingDifference]),
                   [[5,0],[0,2],[5,2],[10,2],[-5,0]]);
  const withheldReference=compare(replay(compactA,0,true),a);
  assert.deepEqual(withheldReference.fieldSteps,[5,5]);
  assert.equal(withheldReference.clockDifference,-1);
  const sensitivity=Object.fromEntries(Object.entries(panels).map(([name,panel])=>[name,{
    suppliedPhasePerFiveClockUnits:phaseControl(panel.clockDifference/5),
    suppliedPhasePerTwoBookings:phaseControl(panel.bookingDifference/2)
  }]));
  assert.deepEqual(sensitivity.fixedBookings,{suppliedPhasePerFiveClockUnits:[0.5,1],suppliedPhasePerTwoBookings:[1,0.5]});
  assert.deepEqual(sensitivity.matchedClock,{suppliedPhasePerFiveClockUnits:[1,0.5],suppliedPhasePerTwoBookings:[0.5,1]});
  assert.deepEqual(sensitivity.heldOut,{suppliedPhasePerFiveClockUnits:[0,0.5],suppliedPhasePerTwoBookings:[0.5,1]});
  return {
    release:packet.release,run:packet.run,cameraSha,wasmSha:sha(wasm),
    tagSource:s,clockFace:face,panels,sensitivity,withheldReference,
    oneFaceRangingControl:rimRangingControl(),
    clockMeaning:'Elapsed field-clock units on separately timed route copies. The disjoint clock advances on the apparatus schedule and reads its own two rational words.',
    taggedProperTime:null,taggedPhaseAcquisition:null,restEnergyAnchor:null
  };
}

function jointBirthClock(){
  const face=referenceFace(), calendar=[3,-7,7,-3];
  const terms=materialTerms(kernel,'repair',0,6);
  const coins=Array.from(new Set(terms.map(term=>term.coin))).sort();
  assert.deepEqual(coins,[0,1]);
  function replay(coin,dwell,hops){
    const {route,steps}=routeSchedule([...Array(dwell).fill(0),...hops]);
    assert.equal(route.at(-1),s);
    const branches=terms.map((term,index)=>({term,index})).filter(entry=>entry.term.coin===coin);
    assert.equal(branches.length,2);
    branches.sort((a,b)=>a.term.left-b.term.left);
    const outcomes=branches.map(({term,index})=>{
      const incoming=init.map((word,i)=>i===0?[...refEdges[i],rational(0)]:word);
      const field=new ElectricField([...oriented,...refEdges],[rim],incoming);
      const stocks=new Map(rim.map(v=>[BigInt(v),0]));
      stocks.set(BigInt(forbidden),6);
      for(const v of support) stocks.set(BigInt(v),1);
      checkGauss(field,stocks);
      const written=field.compare(kernel,'repair',stocks,s,forbidden,index);
      assert.deepEqual(written.term,term);
      const clock=parkedClock(face);
      const fieldHistory=[];
      const arm=replayRoute(term.left,route,steps,true,record=>{
        clock.step();
        fieldHistory.push(fieldWord(record));
      },field,stocks);
      assert.deepEqual([stocks.get(BigInt(s)),stocks.get(BigInt(forbidden))],[term.left,term.right]);
      return {
        reunionStocks:[term.left,term.right],
        collar:term.collar,
        formingLinkFluxThirds:showFraction(field.read(s,forbidden)),
        materialAmplitudeHalves:term.amplitudeHalves*arm.amplitude,
        fieldHistory,
        rimAndMagneticWord:fieldWord(field),
        heldReferenceFluxThirds:refEdges.slice(1).map(edge=>showFraction(field.read(...edge))),
        exchanges:arm.exchanges,
        quietComparisons:arm.quietReadouts,
        clock:clock.records()
      };
    });
    const [upperLeft,lowerLeft]=outcomes;
    assert.deepEqual(outcomes.map(arm=>arm.reunionStocks),[[4,5],[5,4]]);
    assert.deepEqual(outcomes.map(arm=>arm.collar),[-2,-2]);
    assert.deepEqual(outcomes.map(arm=>arm.formingLinkFluxThirds),['0','-3']);
    assert.deepEqual(outcomes.map(arm=>arm.materialAmplitudeHalves),[1,-1]);
    assert.deepEqual(upperLeft.clock,lowerLeft.clock);
    assert.deepEqual(upperLeft.heldReferenceFluxThirds,lowerLeft.heldReferenceFluxThirds);
    const fieldMatches=JSON.stringify(upperLeft.rimAndMagneticWord)===JSON.stringify(lowerLeft.rimAndMagneticWord);
    const [a,b]=outcomes.map(arm=>arm.materialAmplitudeHalves);
    const overlap=fieldMatches?2*a*b/(a*a+b*b):0;
    // The crossed axes resolve the imaginary quadrature; XX and YY both read the real one.
    const signs=(re,im)=>({XX:re,XY:im,YX:0-im,YY:re,ZZ:-1});
    return {
      coin,coinProbability:(a*a+b*b)/4,dwell,outcomes,fieldMatches,
      comparison:{
        joint:signs(overlap,0),
        suppliedQuarterTurn:signs(0,0-overlap),
        unreadFormingLink:signs(0,0)
      }
    };
  }
  const panels=coins.flatMap(coin=>[0,5,10].map(dwell=>replay(coin,dwell,calendar)));
  for(const panel of panels){
    assert(panel.fieldMatches);
    for(const arm of panel.outcomes){
      assert.deepEqual(arm.rimAndMagneticWord,Array(7).fill('0'));
      assert.equal(arm.exchanges,20);
      assert.equal(arm.clock.elapsed,panel.dwell+calendar.length);
    }
    assert.notDeepEqual(panel.outcomes[0].fieldHistory, panel.outcomes[1].fieldHistory);
    assert.deepEqual(panel.comparison.joint,{XX:-1,XY:0,YX:0,YY:-1,ZZ:-1});
  }
  const openedRimControl=replay(coins[0],0,[3,-7,-3,7]);
  assert(!openedRimControl.fieldMatches);
  assert.equal(openedRimControl.outcomes[0].exchanges,panels[0].outcomes[0].exchanges);
  assert.deepEqual(openedRimControl.outcomes[0].clock,panels[0].outcomes[0].clock);
  return {
    release:packet.release,run:packet.run,cameraSha,wasmSha:sha(wasm),rim,clockFace:face,
    formationOwners:[s,forbidden],support,calendar,panels,openedRimControl,
    detector:'Gauss-sector compression of the paired stock sign effects, with the forming link included. The phase-free field lift acts as a permutation of sharp field words. The intermediate field words in this replay are diagnostics; retaining them in an apparatus would disclose the branch.',
    taggedProperTime:null,restEnergyAnchor:null
  };
}

const mode=process.argv[3];
if(mode==='--verify-observer-readout'){
  const receipt=JSON.parse(readFileSync(new URL('./observer-phase.json',import.meta.url)));
  assert.deepEqual(phaseReadout(),receipt);
  console.log('Verified observer readout from the charged birth and all six reunion controls.');
}else if(mode==='--verify-timed-routes'){
  const receipt=JSON.parse(readFileSync(new URL('./timed-routes.json',import.meta.url)));
  assert.deepEqual(timedRoutes(),receipt);
  console.log('Verified the independent reference clock and the crossed route controls.');
}else if(mode==='--timed-routes'){
  console.log(JSON.stringify(timedRoutes(),null,2));
}else if(mode==='--verify-joint-birth-clock'){
  const receipt=JSON.parse(readFileSync(new URL('./joint-birth-clock.json',import.meta.url)));
  assert.deepEqual(jointBirthClock(),receipt);
  console.log('Verified the common birth reunion, reference clocks and joint sign controls.');
}else if(mode==='--joint-birth-clock'){
  console.log(JSON.stringify(jointBirthClock(),null,2));
}else{
  assert(mode===undefined||mode==='--observer-readout','Unknown charge echo output mode');
  console.log(JSON.stringify(mode==='--observer-readout'?phaseReadout():echoReceipt,null,2));
}
