// Rebuild the winding analyzer from the Collider's flux-changing swap columns.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const {n, ground, ground_potential: potential, panels} = JSON.parse(readFileSync(0, "utf8"));
const source = JSON.parse(readFileSync(new URL("../native.json", import.meta.url), "utf8"));
const dir = resolve(process.argv[2], "docs/LSS");
const wasm = readFileSync(resolve(dir, "engine/lss.wasm"));
const reader = resolve(dir, "electric-field.js");
const digest = x => createHash("sha256").update(x).digest("hex");
assert.equal(digest(wasm), source.wasm_sha256);
assert.equal(digest(readFileSync(reader, "utf8").replaceAll("\r\n","\n")), source.reader_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, rational, materialTerms} = await import(pathToFileURL(reader).href);
const ring = source.target_ring;
const mod = i => (i%10+10)%10;
const asRational = x => rational(...x.split("/").map(BigInt));
// The altered projector coefficient is constant on every exchange block,
// symmetric in its endpoints and keyed to the native charge words.
function changedGain(a,b) {
  const charged = stock => kernel.electric_charge_thirds(stock) !== 0;
  return ((a===0 && charged(b)) || (b===0 && charged(a))) ? .5 : 1;
}
for (let a=0; a<7; a++) for (let b=0; b<7; b++) {
  const gain = changedGain(a,b);
  assert.equal(gain,changedGain(b,a));
  for (const t of materialTerms(kernel,"exchange",a,b))
    assert.equal(gain,changedGain(t.left,t.right));
}
assert.equal(changedGain(5,0),.5);
assert.equal(changedGain(4,0),1);
function home() {
  const word = source.connector.home;
  return {field: new ElectricField(source.edges, [],
    source.edges.map(([a,b],i) => [a,b,asRational(word.field[i])])),
    stocks: new Map(source.sites.map((a,i) => [BigInt(a),word.stocks[i]]))};
}
function move({field,stocks}, i, step) {
  const a = ring[mod(i)], b = ring[mod(i+step)];
  const rec = field.compare(kernel, "exchange", stocks, a, b, 0);
  assert.deepEqual(rec.before,[5,0]);
  assert.deepEqual([rec.term.left,rec.term.right,rec.term.amplitudeHalves],[0,5,2]);
  assert.deepEqual(rec.peer,rational(-rec.outward.n,rec.outward.d));
  for (const [site, stock] of stocks)
    assert.deepEqual(field.enclosed([site]),rational(kernel.electric_charge_thirds(stock)));
}
function fieldEnergy({field}) {
  let total = 0n;
  // All other seam words are common to these preparations and cancel.
  for (let r=0; r<10; r++) {
    const f = field.read(ring[r],ring[(r+1)%10]);
    assert.equal(f.d,1n);
    total += f.n*f.n;
  }
  return rational(total,36n);
}
assert.equal(ground.length,n.length);
assert.equal(n[0],-35);
assert.equal(n.at(-1),35);
for (let t=0; t<n.length; t++) assert.equal(n[t],t-35);
for (const step of [1,-1]) {
  const state = home();
  for (let i=0; Math.abs(i)<=35; i+=step) {
    assert.deepEqual(fieldEnergy(state),asRational(potential[i+35]));
    move(state,i,step);
  }
}
// Read each matched bond with its actual oriented endpoints. The native swap
// above has +1 on every crossed word; the projector gives -J/2 in H.
for (const {k,axis,tickets} of panels) {
  const law = Array(20).fill(0);
  for (let i=-36; i<=35; i++) {
    const r = mod(i), next = mod(i+1);
    const a = ground[i+35] ?? 0, b = ground[i+36] ?? 0;
    const theta = 2*Math.PI*k*(next-r)/10;
    const projected = axis === "x" ? Math.cos(theta) : Math.sin(theta);
    for (const [s,index] of [[1,0],[-1,1]])
      law[2*r+index] += (a*a+b*b+2*s*a*b*projected)/4;
  }
  assert.equal(tickets.length,20);
  assert.equal(tickets.reduce((a,b)=>a+b),1e12);
  for (let i=0; i<20; i++)
    assert.ok(Math.abs(law[i]-tickets[i]/1e12)<1e-11);
}
