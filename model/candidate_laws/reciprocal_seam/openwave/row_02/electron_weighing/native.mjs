// Reacquire the strict birth, its field impulse and the charged-to-empty loader on the Collider.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync, writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const args = process.argv.slice(2);
assert.ok(args.length === 3 && args[0] === "--collider" && ["--write","--verify"].includes(args[2]),
  "Usage: node native.mjs --collider PATH --verify|--write");
const digest = value => createHash("sha256").update(value).digest("hex");
const textFile = path => readFileSync(path,"utf8").replaceAll("\r\n","\n");
function bound(path, hash) {
  const text = textFile(new URL(path,import.meta.url));
  assert.equal(digest(text),hash);
  return JSON.parse(text);
}
const manifestHash = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac";
const wiringHash = "9ad23f0c879985a8aa91f055557dd4c89b409ddb6d7d7e64e92da3f6095367d0";
const enrollmentHash = "ceadc65ccf5ecddb10b0c4d74b8270d875116f25f8c075df2a576d2b36b5467e";
const dressingHash = "1f91014c99e519a78909d19615e88222c003867ac5dbacd30b8c8c380db70b2f";
const manifest = bound("../../../runs/level202-r7904/manifest.json",manifestHash);
const wiring = bound("../../row_30/collective-wiring.json",wiringHash);
const dressing = bound("../../row_04/released-phase.json",dressingHash);
const booking = bound("../charged_recoil_grating/closed-enrollment.json",enrollmentHash);
assert.equal(manifest.run,wiring.run);
assert.equal(wiring.manifestSHA256,manifestHash);
assert.equal(booking.manifest_sha256,manifestHash);
assert.equal(dressing.wiring_sha256,wiringHash);
const kernelHash = "a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0";
const readerHash = "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6";
const root = resolve(args[1],"docs/LSS"), file = resolve(root,"electric-field.js");
const binary = readFileSync(resolve(root,"engine/lss.wasm"));
assert.equal(digest(binary),kernelHash);
assert.equal(digest(textFile(file)),readerHash);
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {materialTerms,ElectricField,rational,showFraction} = await import(pathToFileURL(file).href);
const real = s => rational(...String(s).split("/").map(BigInt));
const add = (a,b) => rational(a.n*b.d+b.n*a.d,a.d*b.d);
const neg = a => rational(-a.n,a.d);
const squared = a => rational(a.n*a.n,a.d*a.d);
const fieldWork = (after,before) => {
  const diff = add(squared(after),neg(squared(before)));
  return showFraction(rational(diff.n,36n*diff.d));
};
const canonical = (a,b) => a<b ? [a,b] : [b,a];
const circuit = list => list.map((a,i)=>[a,list[(i+1)%list.length]]);
const gates = booking.oriented_gates_owner_peer_slots_rank_receipts_flux;
const target = gates.slice(0,10).map(row=>row[0]);
const reference = gates.slice(10,20).map(row=>row[0]);
assert.deepEqual(gates.slice(0,21).map(row=>row.slice(0,2)),
  [...circuit(target),...circuit(reference),[target[0],reference[0]]]);
const source = [wiring.source.a,wiring.source.b];
assert.deepEqual(source,[1557806150,1557806151]);
assert.deepEqual([wiring.source.rank,wiring.source.receipts,wiring.source.outward],[49,[24,18],-3]);
assert.deepEqual(dressing.edges,wiring.edges.map(e=>[e.a,e.b]));
assert.deepEqual(dressing.faces,wiring.faces);
const enrolled = new Map([...wiring.edges.map(e=>[e.a,e.b]),...gates.map(g=>g.slice(0,2))]
  .map(([a,b])=>[canonical(a,b).join("_"),canonical(a,b)]));
const edges = [...enrolled.values()].sort(([a,b],[c,d])=>a-c || b-d);
const sites = [...new Set(edges.flat())].sort((a,b)=>a-b);
const loads = [0,1,1,1,1,1,2], weak = [0,0,0,0,1,1,2];
const charge = Array.from({length:7},(_,i)=>kernel.electric_charge_thirds(i));
assert.deepEqual(charge,[0,1,1,1,0,-3,-3]);
const sums = (v,a,b) => v[a]+v[b];
const menus = {};
for (const op of ["repair","exchange","withhold"]) {
  let branches = 0, changed = 0;
  for (let a=0;a<7;a++) for (let b=0;b<7;b++) {
    const terms=materialTerms(kernel,op,a,b);
    assert.equal(terms.reduce((s,t)=>s+t.amplitudeHalves**2,0),4);
    for (const t of terms) {
      branches++;
      for (const v of [loads,weak,charge]) assert.equal(sums(v,a,b),sums(v,t.left,t.right));
      if ((a===5)+(b===5) !== (t.left===5)+(t.right===5)) changed++;
    }
  }
  menus[op]={columns:49,nonzero_branches:branches,branches_changing_lower_single_count:changed};
}

function prepare() {
  const inputs = dressing.edges.map(([a,b],i)=>[a,b,real(dressing.initial_gradient[i])]);
  const field = new ElectricField(edges,wiring.faces,inputs);
  const stocks = new Map(sites.map(a=>[BigInt(a),0]));
  for (const a of dressing.initial_colour_references) stocks.set(BigInt(a),1);
  stocks.set(BigInt(source[1]),6);
  return {field,stocks};
}
function gauss({field,stocks}) {
  for (const [a,s] of stocks) assert.deepEqual(field.enclosed([a]),rational(charge[s]));
}
function read(field,a,b) {
  const f=field.read(a,b);
  assert.deepEqual(field.read(b,a),neg(f));
  return f;
}
function compare(state,op,a,b,branch=0) {
  const r=state.field.compare(kernel,op,state.stocks,a,b,branch);
  assert.deepEqual(r.peer,neg(r.outward));
  gauss(state);
  return {owners:[a,b],input:r.before,left:r.term.left,right:r.term.right,
    amplitude_halves:r.term.amplitudeHalves,coin:r.term.coin,collar:r.term.collar,
    prior_thirds:showFraction(r.prior),delta_thirds:r.term.changeThirds,
    flux_thirds:showFraction(r.outward),field_work_c4:fieldWork(r.outward,r.prior)};
}
function capture({field,stocks}) {
  return {stocks:sites.map(a=>stocks.get(BigInt(a))),
    field:edges.map(([a,b])=>showFraction(read(field,a,b)))};
}
const far = [1557806886,1557806887];
function sevenReads(state) {
  const records = [];
  for (let n=0;n<7;n++) {
    gauss(state);
    records.push(showFraction(read(state.field,...far)));
    if(n<6) state.field.step(rational(1,3));
  }
  return records;
}
const prepared = prepare();
gauss(prepared);
const incoming = showFraction(read(prepared.field,...source));
const withheld = compare(prepared,"withhold",...source);
const heldTrace = sevenReads(prepared);
const branches = materialTerms(kernel,"repair",0,6).map((_,i)=>{
  const state=prepare(), record=compare(state,"repair",...source,i);
  return {...record,far_thirds:sevenReads(state)};
});
assert.equal(incoming,"13/17");
assert.equal(branches.filter(t=>t.left===5).reduce((s,t)=>s+t.amplitude_halves**2,0),2);
const charged = branches.findIndex(t=>t.left===5);
const state=prepare();
compare(state,"repair",...source,charged);
const routes = [
  [source[0],reference[9],reference[0],target[0]],
  [source[1],source[0],reference[9],reference[0]],
];
const transport = [];
for (const route of routes) {
  const forward = route.slice(1).map((b,j)=>[route[j],b]);
  for (const [a,b] of [...forward,...forward.slice(0,-1).reverse()]) {
    transport.push(compare(state,"exchange",a,b));
  }
}
const neutral = compare(state,"exchange",reference[0],reference[1]);
assert.deepEqual([neutral.input,neutral.left,neutral.right,neutral.flux_thirds],[[4,0],0,4,"0"]);
const held = capture(state);
const beforeRim = circuit(target).map(([a,b])=>showFraction(read(state.field,a,b)));
const connector = [target[0],reference[0]];
const parked = compare(state,"withhold",...connector);
const outward = compare(state,"exchange",...connector);
const reserve = capture(state);
const afterRim = circuit(target).map(([a,b])=>showFraction(read(state.field,a,b)));
const back = compare(state,"exchange",...connector);
assert.deepEqual(capture(state),held);
assert.deepEqual([parked.input,outward.input,outward.left,outward.right,outward.amplitude_halves],
  [[5,0],[5,0],0,5,2]);
assert.deepEqual(beforeRim,afterRim);
const output = {
  release:manifest.release,run:manifest.run,manifest_sha256:manifestHash,
  collider_commit:"1fe8ebffd533269d62452c7ec92f0a6fc13eb150",wasm_sha256:kernelHash,
  reader_sha256:readerHash,wiring_sha256:wiringHash,closed_enrollment_sha256:enrollmentHash,
  dressing_sha256:dressingHash,charge_thirds:charge,load:loads,weak_constituents:weak,
  native_menus:menus,
  birth:{owners:source,service_rank:wiring.source.rank,original_outward_thirds:wiring.source.outward,
    initial_flux_thirds:incoming,branches,withheld,far_observers:far,withheld_far_thirds:heldTrace},
  target_ring:target,reference_ring:reference,sites,edges,loader:transport,upper_to_reference_1:neutral,
  connector:{owners:connector,parked,outward,inverse:back,home:held,reserve,
    home_rim_outward_thirds:beforeRim,reserve_rim_outward_thirds:afterRim},
};
const path=new URL("native.json",import.meta.url);
if (args[2]==="--write") writeFileSync(path,JSON.stringify(output,null,2)+"\n","utf8");
else assert.deepEqual(output,JSON.parse(readFileSync(path,"utf8")));
console.log("Verified the signed birth, seven far readings, material custody and both connector alternatives.");
