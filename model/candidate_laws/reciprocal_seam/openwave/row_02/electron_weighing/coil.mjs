// Replay all herald outcomes and a reversible electric calibration coil on the pinned Collider.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync, writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [option, checkout, mode] = process.argv.slice(2);
assert.ok(option === "--collider" && checkout && ["--write","--verify"].includes(mode));
const local = name => new URL(name,import.meta.url);
const read = name => JSON.parse(readFileSync(local(name),"utf8"));
const native = read("native.json");
const root = resolve(checkout,"docs/LSS");
const digest = data => createHash("sha256").update(data).digest("hex");
const binary = readFileSync(resolve(root,"engine/lss.wasm"));
const reader = resolve(root,"electric-field.js");
assert.equal(digest(binary),native.wasm_sha256);
assert.equal(digest(readFileSync(reader,"utf8").replaceAll("\r\n","\n")),native.reader_sha256);
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField,rational,showFraction} = await import(pathToFileURL(reader).href);
const dressing = read("../../row_04/released-phase.json");
const chart = read("../../row_30/collective-wiring.json");
for (const [file, hash] of [["../../row_04/released-phase.json",native.dressing_sha256],
                            ["../../row_30/collective-wiring.json",native.wiring_sha256]]) {
  assert.equal(digest(readFileSync(local(file),"utf8").replaceAll("\r\n","\n")),hash);
}
const {sites,edges,target_ring:ring} = native;
const [a,b] = native.birth.owners;
const num = s => rational(...String(s).split("/").map(BigInt));
const pairs = path => path.slice(1).map((next,j)=>[path[j],next]);
function endpointSwap(path) {
  const edges = pairs(path);
  return [...edges,...edges.slice(0,-1).reverse()];
}
function pathBetween(start,end) {
  const queue = [[start]], visited = new Set([start]);
  for (const path of queue) {
    const current = path.at(-1);
    if (current === end) return path;
    for (const [u,v] of edges) {
      if (u!==current && v!==current) continue;
      const next = u===current ? v : u;
      if (!visited.has(next)) { visited.add(next); queue.push([...path,next]); }
    }
  }
  throw Error("No enrolled path between appointed observers");
}
function chamber(occupations,fields) {
  const stocks = new Map(sites.map((s,i)=>[BigInt(s),occupations[i]]));
  const field = new ElectricField(edges,chart.faces,edges.map(([s,t],i)=>[s,t,num(fields[i])]));
  function gauss() {
    for (const [s, stock] of stocks) assert.deepEqual(field.enclosed([s]),rational(kernel.electric_charge_thirds(stock)));
  }
  function apply(op,s,t,outcome=0) {
    const record = field.compare(kernel,op,stocks,s,t,outcome);
    assert.deepEqual(record.peer,rational(-record.outward.n,record.outward.d));
    if (op==="exchange") assert.equal(record.term.amplitudeHalves,2);
    return record;
  }
  function snap() {
    return {stocks:sites.map(s=>stocks.get(BigInt(s))),field:edges.map(([u,v])=>showFraction(field.read(u,v)))};
  }
  function book(sequence) { for (const [s,t] of sequence) apply("exchange",s,t); }
  return {gauss,apply,snap,book};
}
const initialStocks = sites.map(s=>s===b ? 6 : dressing.initial_colour_references.includes(s) ? 1 : 0);
const initialField = edges.map(([s,t])=>{
  const j = dressing.edges.findIndex(([u,v])=>s===u && t===v);
  return j<0 ? "0" : dressing.initial_gradient[j];
});
const home = native.connector.home;
const opening = native.birth.branches.map((expected,index)=>{
  const lab=chamber(initialStocks,initialField);
  const rec=lab.apply("repair",a,b,index);
  assert.deepEqual([rec.term.left,rec.term.right,rec.term.coin,rec.term.collar,rec.term.amplitudeHalves],
                   [expected.left,expected.right,expected.coin,expected.collar,expected.amplitude_halves]);
  const needsSwap=rec.term.left===4;
  if (needsSwap) lab.apply("exchange",a,b);
  else lab.apply("withhold",a,b);
  lab.book([...native.loader,native.upper_to_reference_1].map(r=>r.owners));
  lab.gauss();
  assert.deepEqual(lab.snap(),home);
  return {lower_originally_at:needsSwap?b:a,coin:expected.coin,collar:expected.collar,
          amplitude_halves:expected.amplitude_halves,corrective_exchange:needsSwap};
});
assert.equal(opening.reduce((p,o)=>p+o.amplitude_halves**2,0),4);

// Swap a colour reference and a known external vacancy into two rim slots.
// Two endpoint transpositions around complementary arcs cancel the permutation.
const colour = sites.find((s,i)=>home.stocks[i]===1);
const vacancy = native.reference_ring[0];
assert.equal(home.stocks[sites.indexOf(vacancy)],0);
const docks = [pathBetween(colour,ring[0]),pathBetween(vacancy,ring[1])];
const dock = docks.flatMap(endpointSwap);
const rim = pairs([...ring,ring[0]]);
const coil = [...dock,...endpointSwap([ring[0],ring[1]]),
              ...endpointSwap([...ring.slice(1),ring[0]]),...dock.slice().reverse()];
const rimSign = edges.map(([s,t])=>rim.some(([u,v])=>s===u&&t===v) ? 1 :
                                    rim.some(([u,v])=>s===v&&t===u) ? -1 : 0);
for (let n=-12;n<=12;n++) {
  const lab=chamber(home.stocks,home.field);
  for (let k=0;k<Math.abs(n);k++) lab.book([rim[(n>=0 ? k : 9-k%10)%10]]);
  const old=lab.snap();
  lab.book(coil);
  lab.gauss();
  const changed=lab.snap();
  assert.deepEqual(changed.stocks,old.stocks);
  for (let i=0;i<edges.length;i++) {
    const f=num(old.field[i]);
    assert.deepEqual(num(changed.field[i]),rational(f.n-BigInt(rimSign[i])*f.d,f.d));
  }
  lab.book(coil.slice().reverse());
  lab.gauss();
  assert.deepEqual(lab.snap(),old);
}
const result = {manifest_sha256:native.manifest_sha256,run:native.run,release:native.release,
  collider_commit:native.collider_commit,wasm_sha256:native.wasm_sha256,reader_sha256:native.reader_sha256,
  opening,source:[a,b],home:ring[0],target:ring,colour,vacancy,dock_paths:docks,
  full_exchanges_per_pulse:coil.length,forward_coil_flux_thirds:-1,checked_winding_positions:[-12,12]};
if(mode==="--write") writeFileSync(local("coil.json"),JSON.stringify(result,null,2)+"\n");
else assert.deepEqual(result,read("coil.json"));
console.log("Verified all four native birth branches, reversible coil and reciprocal field changes.");
