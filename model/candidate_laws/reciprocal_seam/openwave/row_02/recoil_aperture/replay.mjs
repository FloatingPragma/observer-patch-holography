// Apply the signed native exchange and two independent endpoint analyzers on the released apertures.
import assert from 'node:assert/strict';
import {createCipheriv, createHash} from 'node:crypto';
import {closeSync, openSync, readFileSync, readSync, writeFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [colliderRoot, runRoot, outputFlag] = process.argv.slice(2);
if (!colliderRoot || !runRoot || (outputFlag && outputFlag !== '--write')) {
  throw Error('Usage: node replay.mjs LDC_CHECKOUT R7904_ARCHIVE [--write]');
}
const hash = bytes => createHash('sha256').update(bytes).digest('hex');
const file = name => readFileSync(join(colliderRoot, name));
const {materialTerms} = await import(pathToFileURL(resolve(colliderRoot,'docs/LSS/electric-field.js')));
const {PairBackend} = await import(pathToFileURL(resolve(colliderRoot,'docs/LSS/work-bay-runtime.js')));
const wasm = file('docs/LSS/engine/lss.wasm');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const backend = new PairBackend(kernel, 'wasm');
const manifestBytes = readFileSync(join(runRoot,'manifest.json'));
const manifest = JSON.parse(manifestBytes);
const manifestHash = hash(manifestBytes);
const inputs = {};
function catalogue(name) {
  const bytes = file('docs/LSS/data/excitations/level202-r7904-' + name + '.json');
  const report = JSON.parse(bytes);
  assert.equal(report.native_manifest_sha256, manifestHash);
  assert.equal(report.release, '20261203-electric-seams-v1');
  inputs[name] = hash(bytes);
  return report;
}
const ranking = catalogue('weak-specimen-ranking');
const rim = catalogue('rim-transfer');
assert.equal(manifest.run, 'level202-r7904');
const archiveReads = new Map();
function bytesAt(name, width, index) {
  const key = [name,width,index].join('/');
  if (archiveReads.has(key)) return archiveReads.get(key);
  const fd = openSync(join(runRoot, 'material',name),'r');
  const bytes = Buffer.alloc(width);
  try {
    assert.equal(readSync(fd,bytes,0,width,width*index),width);
  } finally {closeSync(fd);}
  assert.equal(rim.native_input_sha256[name], manifest.files[manifest.run+'/material/'+name].sha256);
  archiveReads.set(key,bytes);
  return bytes;
}
function terminal(row) {
  const load = bytesAt('rows.u8',48,row)[1];
  const charge = bytesAt('electric.i8',8,row).readInt8(6);
  assert.equal(bytesAt('core-mask.u8',1,row)[0],1);
  // Three colour alternatives share the same charge and give identical results on all these gates.
  const stock = load === 0 ? 0 : (charge === -3 ? 5 : charge === 0 ? 4 : 1);
  assert.ok(load === 0 || load === 1);
  assert.equal(kernel.electric_charge_thirds(stock),charge);
  return {row,stock,charge,offset:String(bytesAt('keys.u64',8,row).readBigUInt64LE())};
}
function link(a,b) {
  const graph = bytesAt('neighbors.u32',12,a);
  const slot = [0,1,2].find(s=>graph.readUInt32LE(4*s)===b);
  assert.ok(slot !== undefined);
  const other = bytesAt('reverse.u8',3,a)[slot];
  assert.equal(bytesAt('neighbors.u32',12,b).readUInt32LE(4*other),a);
  assert.equal(bytesAt('reverse.u8',3,b)[other],slot);
  const flux = bytesAt('electric.i8',8,a).readInt8(slot);
  assert.ok(flux !== -128 && flux === -bytesAt('electric.i8',8,b).readInt8(other));
  const guard = bytesAt('rows.u8',48,a)[4+slot] >> 4;
  assert.equal(guard, bytesAt('rows.u8',48,b)[4+other] >> 4);
  return {slot,other,flux,guard};
}

const cases = [];
for (const booking of ranking.branches.lower.top_bookings) {
  const source = terminal(booking.row_index), peer = terminal(booking.partner_row);
  assert.equal(link(source.row,peer.row).guard,1);
  assert.equal(source.charge+peer.charge,-3);
  const vacancy = terminal(booking.receiver_row);
  assert.equal(vacancy.stock,0);
  cases.push({label:'weak-'+booking.component_id,source,peer:vacancy,birthPeer:peer});
}
for (const which of ['lower','upper']) {
  const target = rim.archive.witnesses['named_'+which];
  const [weak,colour1,colour2] = target.weak_near_far_rows.map(terminal);
  assert.equal(colour1.charge,1); assert.equal(colour2.charge,1);
  cases.push({label:'rim-'+which,source:weak,peer:colour1,
    intactPathChargeThirds:weak.charge+colour1.charge+colour2.charge,third:colour2});
}
const witness = rim.archive.witnesses.named_lower;
const gate = witness.booked_routes[2];
cases.push({label:'rim-exit',source:terminal(gate.row),peer:terminal(gate.peer),component:witness.component_id});

const Nc = [0,1,1,1,0,0,0];
const Nw = [0,0,0,0,1,1,2];
const channelCounts = {};
for (const op of ['repair','exchange','withhold']) {
  let total = 0;
  for (let a=0; a<7; a++) for (let b=0; b<7; b++) {
    const outputs=materialTerms(kernel,op,a,b);
    for (const t of outputs) {
      for (const charge of [Nc,Nw]) assert.equal(charge[a]+charge[b],charge[t.left]+charge[t.right]);
      total++;
    }
  }
  channelCounts[op]=total;
}

const shots = 131072;
const banks = [];
function measure(label, probability) {
  const cipher = createCipheriv('aes-256-ctr',createHash('sha256').update('recoil-aperture-v1/'+label).digest(),Buffer.alloc(16));
  const draws = cipher.update(Buffer.alloc(4*shots));
  let count = 0;
  for (let i=0; i<shots; i++) count += draws.readUInt32LE(4*i)/2**32 < probability;
  banks.push({count,probability});
  return count;
}
const matrix = entries => Float64Array.from(entries);
const initial = matrix([1,0,0,0,0,0,0,0]);
const even = matrix([.5,0,.5,0,.5,0,.5,0]);
const odd = matrix([.5,0,-.5,0,-.5,0,.5,0]);
const exchangeQuarter = matrix([Math.SQRT1_2,0,0,Math.SQRT1_2,0,Math.SQRT1_2,Math.SQRT1_2,0]);
const trace = a => a[0]+a[6];
const rounded = x => Math.round(x*1e12)/1e12;
function read(k, label) {
  const selected = backend.apply(even, initial, 1);
  assert.equal(trace(selected),.5);
  const state = selected.map(x=>x/trace(selected));
  const turn = matrix([1,0,0,0,0,0,Math.cos(k),Math.sin(k)]);
  const out = backend.apply(turn,state,1);
  const q = trace(backend.apply(odd,out,1));
  const arrival = backend.apply(exchangeQuarter,out,1)[6];
  const ordinary = out[6];
  assert.ok(Math.abs(q-Math.sin(k/2)**2) < 1e-12);
  assert.ok(Math.abs(arrival-(1+Math.sin(k))/2) < 1e-12);
  assert.ok(Math.abs(ordinary-.5) < 1e-12);
  return {oddEnergy:rounded(q),exchangedArrival:rounded(arrival),ordinaryArrival:rounded(ordinary),
    counts:[q,arrival,ordinary].map((p,i)=>measure(label+'/'+i,p))};
}
for (const specimen of cases) {
  const {source,peer} = specimen;
  const gate = link(source.row,peer.row);
  assert.equal(gate.guard,0);
  const a = source.stock, b=peer.stock;
  assert.notEqual(a,b);
  for (const [left,right] of [[a,b],[b,a]]) {
    const quiet = materialTerms(kernel,'repair',left,right);
    assert.equal(quiet.length,1);
    assert.deepEqual(quiet.map(t=>[t.left,t.right,t.amplitudeHalves,t.changeThirds,t.collar]),[[left,right,2,0,null]]);
  }
  const [moved] = materialTerms(kernel,'exchange',a,b);
  const [back] = materialTerms(kernel,'exchange',moved.left,moved.right);
  const transfer = source.charge-peer.charge;
  assert.deepEqual([moved.left,moved.right,moved.changeThirds,back.changeThirds],[b,a,0-transfer,transfer]);
  specimen.gate = gate;
  specimen.transferThirds = transfer;
  specimen.fieldAfterSwapThirds = gate.flux+moved.changeThirds;
  specimen.reads = {};
  // Common electric impulse at one end, expressed in radians per positive charge third.
  for (const eighths of [-2,-1,0,1,2]) {
    specimen.reads['electric'+eighths] = read(transfer*eighths*Math.PI/8,specimen.label+'/electric/'+eighths);
  }
  const stockLoad = stock => Nw[stock]+Nc[stock];
  const loadTransfer = stockLoad(a)-stockLoad(b);
  // Apply the same phase per occupied load at the endpoint, independent of electric charge.
  specimen.reads.loadGradient = read(loadTransfer*Math.PI/4,specimen.label+'/load-gradient');
  specimen.conservedTotalsOnComparedLink = {weak:Nw[a]+Nw[b],colour:Nc[a]+Nc[b]};
  // An occupation-selective analyzer calibrates the word angle directly even for the neutral specimen.
  for (const quarters of [1,2,3]) {
    specimen.reads['word'+quarters] = read(quarters*Math.PI/4,specimen.label+'/word/'+quarters);
  }
  // Supplying an electric turn to the untouched sharp source only adds an unobservable common phase.
  const sharp = backend.apply(matrix([1,0,0,0,0,0,-1,0]),initial,1);
  assert.deepEqual(Array.from(sharp),Array.from(initial));
}
// Exchange the two actual weak members across the shared edge. Every incident material term is included.
const upperWeak = terminal(52), lowerWeak = terminal(40);
const shared = link(52,40);
assert.equal(shared.guard,1);
const front = materialTerms(kernel,'exchange',upperWeak.stock,lowerWeak.stock)[0];
const returnTerm = materialTerms(kernel,'exchange',front.left,front.right)[0];
const centralFlux = shared.flux + front.changeThirds;
assert.equal(shared.flux,3);
assert.equal(centralFlux,0);
assert.equal(centralFlux+returnTerm.changeThirds,shared.flux);
const touched = new Map();
for (const weakHome of [52,40]) {
  const graph = bytesAt('neighbors.u32',12,weakHome);
  for (const s of [0,1,2]) {
    const other=graph.readUInt32LE(4*s);
    const [u,v]=[weakHome,other].sort((a,b)=>a-b);
    const key=u+'/'+v;
    if (touched.has(key)) continue;
    const edge=link(u,v);
    const stocks=[terminal(u).stock,terminal(v).stock];
    const after=[u,v].map((row,i)=>row===52?front.left:row===40?front.right:stocks[i]);
    assert.notEqual(stocks[0],stocks[1]);
    assert.notEqual(after[0],after[1]);
    assert.ok([...stocks,...after].every(z=>Nc[z]+Nw[z]===1));
    touched.set(key,{rows:[u,v],beforeStocks:stocks,afterStocks:after,fluxBefore:edge.flux,
      fluxAfter:key==='40/52'?0-centralFlux:edge.flux,meanMaterialBefore:.5,meanMaterialAfter:.5});
  }
}
assert.equal(touched.size,5);
const gain=(centralFlux**2-shared.flux**2)/18;
const h=1/3, kappa=18;
const phaseCases=[];
for (const direction of [1,-1,0]) {
  const fluxA=direction===-1?centralFlux:shared.flux;
  const fluxB=direction===1?centralFlux:shared.flux;
  for (const ticks of [1,4,9]) {
    // The comparison is the registered seam electric factor, isolated before a common read.
    const rotation=f=>-ticks*h*f*f/(2*kappa);
    const d=matrix([Math.cos(rotation(fluxA)),Math.sin(rotation(fluxA)),0,0,0,0,
      Math.cos(rotation(fluxB)),Math.sin(rotation(fluxB))]);
    const density=backend.apply(d,even,1);
    const sineProbability=backend.apply(exchangeQuarter,density,1)[6];
    const expectedPhase=-direction*ticks*h*9*gain/kappa;
    assert.ok(Math.abs(sineProbability-(1+Math.sin(expectedPhase))/2)<1e-12);
    phaseCases.push({direction,ticks,sineProbability:rounded(sineProbability),
      counts:measure('crossing/'+direction+'/'+ticks,sineProbability)});
  }
}
const crossing={rows:[52,40],originalPathsThirds:[2,-1],exchangedPathsThirds:[-1,2],
  originalCentralFlux:shared.flux,exchangedCentralFlux:centralFlux,restoredCentralFlux:centralFlux+returnTerm.changeThirds,
  electricEnergyChange:gain,affectedMaterialBefore:2.5,affectedMaterialAfter:2.5,
  incident:[...touched.values()],phaseComparison:{h,kappa,banks:phaseCases}};
const offsets = {anchoredWeakSingle:[0,0,0,0,0,0,0],oneExtraPerColour:Nc};
const gaugeExample = {};
for (const [name,offset] of Object.entries(offsets)) {
  // The other colour spectators remain part of the closed preparation.
  gaugeExample[name] = {shiftOfElectronAnchor:offset[5],shiftOfLowerRim:2*offset[1]+offset[5],
    shiftOfUpperRim:2*offset[1]+offset[4]};
  for (const {source,peer} of cases) {
    const shift=offset[source.stock]+offset[peer.stock];
    const phase=matrix([Math.cos(shift),Math.sin(shift),0,0,0,0,Math.cos(shift),Math.sin(shift)]);
    const reference=backend.apply(even,initial,1);
    const shifted=backend.apply(phase,reference,1);
    assert.ok(shifted.every((x,i)=>Math.abs(x-reference[i])<1e-12));
  }
}
const radius99=Math.sqrt(Math.log(2*banks.length/.01)/(2*shots))+1/2**32;
for (const {count,probability} of banks) assert.ok(Math.abs(count/shots-probability)<=radius99);
const [a,b,held]=[1,2,3].map(j=>cases[0].reads['word'+j].oddEnergy);
const intercept=(b*b-4*a*a)/(2*(4*a-b));
const p2=a*a+2*intercept*a;
const forecast=Math.sqrt(intercept**2+9*p2)-intercept;
assert.ok(forecast-held > .09);
const inputProjection=createHash('sha256');
for (const [key,bytes] of [...archiveReads].sort(([a],[b])=>a.localeCompare(b,'en'))) inputProjection.update(key+'\n').update(bytes);
const receipt={release:manifest.release,run:manifest.run,manifest_sha256:manifestHash,
  collider_wasm_sha256:hash(wasm),selected_input_hashes:inputs,bounded_archive_projection_sha256:inputProjection.digest('hex'),
  shotsPerBank:shots,banks:banks.length,simultaneous99ProbabilityRadius:rounded(radius99),conservedCountsByNativeTerms:channelCounts,
  oneAnchorOffsetExample:gaugeExample,conditionalShell:{trainingReadings:[a,b],fittedIntercept:rounded(intercept),heldForecast:rounded(forecast),heldReading:held},
  quarkPathInterchange:crossing,cases};
const path=new URL('./readings.json',import.meta.url);
if (outputFlag==='--write') writeFileSync(path,JSON.stringify(receipt,null,2)+'\n');
else assert.deepEqual(receipt,JSON.parse(readFileSync(path)));
console.log(JSON.stringify({cases:cases.length,banks:banks.length,radius99,channelCounts,heldForecast:forecast,heldReading:held}));
