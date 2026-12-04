import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {ElectricField, materialTerms, rational, showFraction} from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const digest = data => createHash('sha256').update(data).digest('hex');
const bytes = file => readFileSync(new URL(file, import.meta.url));
const json = file => JSON.parse(bytes(file));
const wire = json('../../row_30/collective-wiring.json');
const prior = json('../../row_30/collective-response.json');
const collars = json('../../row_19/two-collar-source.json');
const wasmb = bytes('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm');
const kernel = (await WebAssembly.instantiate(wasmb)).instance.exports;
const manifest7904 = bytes('../../../runs/level202-r7904/manifest.json');
assert.equal(digest(manifest7904), wire.manifestSHA256);

const opts = arg => process.argv.indexOf(arg);
if (opts('--archive') >= 0) {
  const folder = process.argv[opts('--archive') + 1];
  assert.equal(digest(readFileSync(folder + '/level202-r7904/manifest.json')), wire.manifestSHA256);
  assert.equal(digest(readFileSync(folder + '/level202-r3000/manifest.json')), collars.runManifestSha256);
}

const q = x => rational(...String(x).split('/').map(BigInt));
const zero = q(0), half = q('1/2'), h = q('1/3');
const add = (a,b) => rational(a.n*b.d+b.n*a.d,a.d*b.d);
const neg = a => rational(-a.n,a.d);
const sub = (a,b) => add(a,neg(b));
const mul = (a,b) => rational(a.n*b.n,a.d*b.d);
const sum = xs => xs.reduce(add,zero);
const out = showFraction;
const equal = (a,b) => assert.equal(out(a),out(b));
const sq = a => mul(a,a);

const edges = wire.edges.map(g => [g.a,g.b]);
const faces = wire.faces;
const src = [wire.source.a,wire.source.b];
const s = edges.findIndex(([a,b]) => a === src[0] && b === src[1]);
assert(s >= 0);
const incidence = faces.map(face => {
  const arc = face.map((a,i) => [a,face[(i+1)%face.length]]);
  return edges.map(([a,b]) => arc.some(([x,y]) => x===a && y===b) ? 1 :
    arc.some(([x,y]) => x===b && y===a) ? -1 : 0);
});
assert.deepEqual(incidence.map(row => row[s] !== 0),[true,false,false]);
const onFace = (f,e) => q(incidence[f][e]);
function exposed(chart) {
  return {e:edges.map(([a,b]) => chart.read(a,b)),
    b:faces.map(cycle => chart.faces.get(cycle.join(','))?.magnetic ?? zero)};
}
function newChart(e, enabled) {
  return new ElectricField(edges,faces.filter((_,i) => enabled.includes(i)),
    edges.map(([a,b],i) => [a,b,e[i]]));
}
const curl = (e,f) => sum(e.map((x,i) => mul(onFace(f,i),x)));
// Energy here is in squared thirds-of-charge units. Divide by 9 for
// the established squared-electric-unit convention of the remote pickup.
function storage({e,b}) {
  return {e:e.map(x=>mul(half,sq(x))),
    b:b.map((x,f)=>mul(half,mul(x,sub(x,mul(h,curl(e,f))))))};
}

const impulse = q(wire.source.outward);
const gradient = prior.charged_postbirth_static_flux_thirds.map(q);
const transverse = prior.empty_divergence_free_initial_flux_thirds.map(q);
const after = gradient.map((x,i) => add(x,transverse[i]));
const before = after.map((x,i) => i===s ? sub(x,impulse) : x);
const circulationReversed = gradient.map((x,i) => sub(x,transverse[i]));
const initial = newChart(before,[0,1,2]);
const stocks = new Map(edges.flat().map(a=>[BigInt(a),0]));
stocks.set(BigInt(src[1]),6);
for (const a of prior.calibrated_charge_reference_sites) stocks.set(BigInt(a),1);
const branch = materialTerms(kernel,'repair',0,6).findIndex(t=>t.changeThirds===wire.source.outward && t.coin===0);
assert(branch >= 0);
const launch = initial.compare(kernel,'repair',stocks,...src,branch);
assert.deepEqual(exposed(initial).e,after);
assert.equal(launch.term.collar,-2);
const launchWork = sub(storage(exposed(initial)).e[s],storage(exposed(newChart(before,[0,1,2]))).e[s]);
const launchQuiet = newChart(before,[0,1,2]);
const quietStock = new Map(stocks);
quietStock.set(BigInt(src[0]),0);
quietStock.set(BigInt(src[1]),6);
const noFlowBranch = materialTerms(kernel,'repair',0,6).findIndex(t=>t.changeThirds===0);
assert.equal(launchQuiet.compare(kernel,'repair',quietStock,...src,noFlowBranch).term.changeThirds,0);
assert.deepEqual(exposed(launchQuiet).e,before);

// Keep the outside seam clocks and read heads wired. The intervention
// parks only the last face's update, with its initial magnetic reading zero.
const park = e => newChart(e,[0,1]);
const full = e => newChart(e,[0,1,2]);
const arms = {
  birth: [initial,park(after)],
  quiet: [launchQuiet,park(before)],
  reversedCirculation: [full(circulationReversed),park(circulationReversed)],
  emptyWithCirculation: [full(transverse),park(transverse)],
  neutralErased: [full(after),park(after)],
};
const erasedStocks = new Map(stocks);
erasedStocks.set(BigInt(src[1]),0);
for (const material of [stocks,erasedStocks]) {
  const released = full(after);
  for (const [a,b] of edges) {
    const reading = released.compare(kernel,'repair',material,a,b,0);
    assert.equal(reading.term.changeThirds,0);
    assert.equal(reading.term.collar,null);
    assert.deepEqual([reading.term.left,reading.term.right],reading.before);
  }
  assert.deepEqual(exposed(released).e,after);
}
const cutEdges = incidence[2].map((x,i) => x && !incidence[1][i] ? i : -1).filter(i => i>=0);
assert.equal(cutEdges.length,5);
const regionStorage = now => sum([...cutEdges.map(i=>now.e[i]),now.b[2]]);
const cutIncludes = new Set(cutEdges);
const steps = 8;
const records = [];
const emptyRecords = [];
let budget = regionStorage(storage(exposed(arms.birth[0])));
const brokenBudget = budget;
let emptyBudget = regionStorage(storage(exposed(arms.emptyWithCirculation[0])));
const emptyAtLaunch = emptyBudget;
function fieldRead(chart,step) {
  return {localUpdate:step, emittedOrReceivedSeam:out(exposed(chart).e[s]),
    farFace:out(exposed(chart).b[2])};
}
const trace = Object.fromEntries(Object.entries(arms).map(([key,[a,b]])=>[key,[{
  ...fieldRead(a,0),parkedReturn:out(exposed(b).e[s]),returnContrast:'0'}]]));
let localChecks = 0;
for (let n=1;n<=steps;n++) {
  for (const [key,[a,b]] of Object.entries(arms)) {
    const prev = exposed(a), old = storage(prev);
    a.step(h); b.step(h);
    const next = exposed(a), current = storage(next);
    const flow = incidence.map((row,f)=>row.map((sigma,i)=>mul(mul(mul(half,h),q(sigma)),
      mul(next.b[f],add(prev.e[i],next.e[i])))));
    for (const [i,x] of current.e.entries()) {
      equal(sub(x,old.e[i]),sum(flow.map(row=>row[i])));
      localChecks++;
    }
    for (const [f,x] of current.b.entries()) {
      equal(sub(x,old.b[f]),neg(sum(flow[f])));
      localChecks++;
    }
    const returnContrast = sub(next.e[s],exposed(b).e[s]);
    trace[key].push({...fieldRead(a,n),parkedReturn:out(exposed(b).e[s]),returnContrast:out(returnContrast)});
    if (key==='birth') {
      const influx = neg(sum(flow[2].filter((_,i)=>!cutIncludes.has(i))));
      budget = add(budget,influx);
      equal(budget,regionStorage(current));
      records.push({update:n,influx:out(influx),receivedStorage:out(regionStorage(current)),
        predictedStorage:out(budget),withInletOmittedResidual:out(sub(regionStorage(current),brokenBudget))});
    }
    if (key==='emptyWithCirculation') {
      const influx = neg(sum(flow[2].filter((_,i)=>!cutIncludes.has(i))));
      emptyBudget = add(emptyBudget,influx);
      equal(emptyBudget,regionStorage(current));
      emptyRecords.push({update:n,influx:out(influx),receivedStorage:out(regionStorage(current)),
        gainFromLaunch:out(sub(emptyBudget,emptyAtLaunch))});
    }
  }
  equal(q(trace.birth[n].returnContrast),q(trace.neutralErased[n].returnContrast));
  equal(q(trace.birth[n].returnContrast),q(trace.emptyWithCirculation[n].returnContrast));
  equal(q(trace.birth[n].returnContrast),neg(q(trace.reversedCirculation[n].returnContrast)));
  equal(q(trace.quiet[n].returnContrast),zero);
}
const firstNonzero = (arr,key) => arr.find(row=>q(row[key]).n!==0n);
const outward = firstNonzero(trace.birth,'farFace');
const echo = firstNonzero(trace.birth,'returnContrast');
const inlet = firstNonzero(records,'influx');
assert.equal(outward.localUpdate,3);
assert.equal(echo.localUpdate,5);
assert.equal(inlet.update,3);
assert.equal(firstNonzero(records,'withInletOmittedResidual').update,3);
assert.equal(firstNonzero(emptyRecords,'influx').update,3);

// Outgoing fields on the already measured two-collar chart determine the
// incoming field for each named native term. The magnetic register is zero,
// so these are exact native stroke work values on a common electrical scale.
const prepped = collars.identicalReadingsAtRelease.signedSeams.map(q);
const directed = collars.sourceGateways.map(({a,b})=>{
  const i = collars.seamOffsetsInOrder.findIndex(([x,y])=>(x===a&&y===b)||(x===b&&y===a));
  assert(i >= 0);
  return collars.seamOffsetsInOrder[i][0]===a ? prepped[i] : neg(prepped[i]);
});
equal(q(collars.identicalReadingsAtRelease.magnetic),zero);
const collarWork = collars.words.map(word => {
  const two = word.map((c,k)=>{
    const [a,b] = c===2 ? [6,0] : [0,6];
    const term = materialTerms(kernel,'repair',a,b).find(t=>t.left===4 && t.right===5 && t.coin===0);
    assert.equal(term.collar,c);
    const outgoing = directed[k];
    const incoming = sub(outgoing,q(term.changeThirds));
    return {collar:c,current:term.changeThirds,fieldWork:out(mul(half,sub(sq(outgoing),sq(incoming))))};
  });
  return {word,strokes:two,total:out(sum(two.map(x=>q(x.fieldWork))))};
});
const connected = sum(collarWork.map(({total},i)=>mul(q(i===0||i===3?'1/8':'-1/8'),q(total))));
equal(connected,zero);
assert.ok(new Set(collarWork.map(r=>r.total)).size>1);
const report = {
  release:'20261203-electric-seams-v1',level202R7904ManifestSha256:wire.manifestSHA256,
  level202R3000ManifestSha256:collars.runManifestSha256,wasmSha256:digest(wasmb),
  units:'field storage and work in squared thirds of charge, no proper time conversion',
  sourceSeam:src,sourceObserver:src[0],farFace:faces[2],
  farRegionSeams:cutEdges.map(i=>edges[i]),launchFieldWork:out(launchWork),
  faceAndSeamBalanceChecks:localChecks,firstOutwardResponse:outward,firstReturnResponse:echo,
  firstInletTransfer:inlet,farBudget:records,farBudgetEmptyWithCirculation:emptyRecords,trace,
  twoCollarWork:{seams:collars.sourceGateways,armReadings:collarWork,connectedFieldWork:out(connected)}
};
const encoded = JSON.stringify(report,null,2)+'\n';
if (opts('--verify')>=0) {
  assert.equal(encoded,bytes('receipt.json').toString());
  console.log('Verified',localChecks,'local balances, independent far budget, one reflected reply and four collar controls.');
} else process.stdout.write(encoded);
