// Compile a sharp charged walk on one enrolled face of a fresh source-balanced replica.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync,writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [option,checkout,mode] = process.argv.slice(2);
assert.ok(option === "--collider" && checkout && ["--write","--verify"].includes(mode));
const local = file => new URL(file,import.meta.url);
const normalized = file => readFileSync(file,"utf8").replaceAll("\r\n","\n");
const digest = value => createHash("sha256").update(value).digest("hex");
const native = JSON.parse(normalized(local("../native.json")));
const manifestText = normalized(local("../../../../runs/level202-r7904/manifest.json"));
assert.equal(digest(manifestText),native.manifest_sha256);
assert.equal(JSON.parse(manifestText).run,native.run);
const wiringText = normalized(local("../../../row_30/collective-wiring.json"));
assert.equal(digest(wiringText),native.wiring_sha256);
const chart = JSON.parse(wiringText);
const root = resolve(checkout,"docs/LSS");
const binary = readFileSync(resolve(root,"engine/lss.wasm"));
const reader = resolve(root,"electric-field.js");
assert.equal(digest(binary),native.wasm_sha256);
assert.equal(digest(normalized(reader)),native.reader_sha256);
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField,rational,showFraction} = await import(pathToFileURL(reader).href);
const ring = chart.faces[1];
const [a,b] = native.birth.owners, A=ring[0], B=ring[3];
assert.deepEqual([a,b,native.birth.service_rank],[chart.source.a,chart.source.b,chart.source.rank]);
const colours = chart.faces[2].slice(2,5);
const pairs = path => path.slice(1).map((next,j)=>[path[j],next]);
const argsFor = (path,flux) => pairs(path).map(([x,y])=>[x,y,flux]);
const arms = [ring.slice(0,4),[A,...ring.slice(3).reverse()]];
const sourced = [
  [b,A,rational(-3)],...arms.flatMap(arm=>argsFor(arm,rational(-3,2))),
  ...pairs([B,...colours]).map(([x,y],i)=>[x,y,rational(-3+i)])
];
const {sites,edges} = native;
const decode = s => rational(...String(s).split("/").map(BigInt));
function book() {
  const field = new ElectricField(edges,chart.faces,sourced);
  const stocks = new Map(sites.map(x=>[BigInt(x),0]));
  stocks.set(BigInt(b),6);
  colours.forEach((x,i)=>stocks.set(BigInt(x),1+i));
  return {field,stocks};
}
function gauss({field,stocks}) {
  for (const [site,label] of stocks)
    assert.deepEqual(field.enclosed([site]),rational(kernel.electric_charge_thirds(label)));
}
function word({stocks,field}) {
  return {stocks:sites.map(x=>stocks.get(BigInt(x))),field:edges.map(([x,y])=>showFraction(field.read(x,y)))};
}
function fromWord(w) {
  return {stocks:new Map(sites.map((s,i)=>[BigInt(s),w.stocks[i]])),
    field:new ElectricField(edges,chart.faces,edges.map(([x,y],i)=>[x,y,decode(w.field[i])]))};
}
function compare(state,op,x,y,branch=0) {
  const r = state.field.compare(kernel,op,state.stocks,x,y,branch);
  assert.deepEqual(r.peer,rational(-r.outward.n,r.outward.d));
  gauss(state);
  return {owners:[x,y],before:r.before,after:[r.term.left,r.term.right],coin:r.term.coin,
    collar:r.term.collar,amplitude_halves:r.term.amplitudeHalves,
    outward_thirds:[showFraction(r.prior),showFraction(r.outward)]};
}
const prepared = book();
gauss(prepared);
for (const arm of arms) for (const [x,y] of pairs(arm))
  assert.deepEqual(prepared.field.read(x,y),rational(-3,2));
const initial = word(prepared);
const branches = [];
let launch;
for (let branch=0; branch<4; ++branch) {
  const state = book();
  const write = compare(state,"repair",a,b,branch);
  const stored = native.birth.branches[branch];
  assert.deepEqual([write.amplitude_halves,write.coin,write.collar,...write.after],
    [stored.amplitude_halves,stored.coin,stored.collar,stored.left,stored.right]);
  const feedback = write.after[0]===5 ? [compare(state,"exchange",a,b)] : [];
  feedback.push(compare(state,"exchange",b,A));
  const result = word(state);
  if (launch) assert.deepEqual(launch,result);
  launch = result;
  assert.equal(state.stocks.get(BigInt(a)),4);
  assert.equal(state.stocks.get(BigInt(A)),5);
  branches.push({write,feedback});
}
// Relative to A, the two open directions are the two separately supplied arms.
// Decommission the odd-projector on one antipodal bond. Its diagonal load booking stays on.
const path = [ring[4],ring[5],A,ring[1],ring[2],B];
function family(coil) {
  const state = fromWord(launch);
  const turns = coil ? pairs([...ring,A]).map(([x,y])=>compare(state,"exchange",x,y)) : [];
  assert.deepEqual(word(state).stocks,launch.stocks);
  const basis = [];
  for (let j=0;j<path.length;j++) {
    const s = fromWord(word(state)), home = path.indexOf(A);
    const route = j<=home ? path.slice(j,home+1).reverse() : path.slice(home,j+1);
    for (const [x,y] of pairs(route)) compare(s,"exchange",x,y);
    basis.push(word(s));
  }
  const crossings=[];
  for (let j=0;j<path.length-1;j++) {
    const [x,y] = path.slice(j,j+2), s = fromWord(basis[j]);
    const forward = compare(s,"exchange",x,y);
    assert.deepEqual(word(s),basis[j+1]);
    const backward = compare(s,"exchange",y,x);
    assert.deepEqual(word(s),basis[j]);
    crossings.push({forward,backward});
  }
  // Quotienting out an uninspected inactive bond requires it to act identically
  // on the whole joint word. Check every non-incident open-path booking in each column.
  for (let j=0;j<basis.length;j++) for (const [x,y] of pairs(path)) {
    if (path[j]===x || path[j]===y) continue;
    const s=fromWord(basis[j]);
    const stay=compare(s,"exchange",x,y);
    assert.equal(stay.amplitude_halves,2);
    assert.deepEqual(word(s),basis[j]);
  }
  return {turns,crossings,words:basis};
}
const echo = pairs(path).map(([x,y])=>{
  const field=new ElectricField(edges,chart.faces,[]);
  const stocks=new Map(sites.map(s=>[BigInt(s),s===x?4:0]));
  const ref={stocks,field}, before=word(ref);
  const out=compare(ref,"exchange",x,y), back=compare(ref,"exchange",y,x);
  assert.deepEqual(word(ref),before);
  return {out,back};
});
const receipt = {run:native.run,manifest_sha256:native.manifest_sha256,collider_commit:native.collider_commit,
  wasm_sha256:native.wasm_sha256,reader_sha256:native.reader_sha256,wiring_sha256:native.wiring_sha256,
  source_owners:[a,b],replica_birth_rank_address:native.birth.service_rank,
  colour_owners:colours,sites,edges,arms,path,initial,branches,neutral_echo:echo,balanced:family(false),wound:family(true)};
const out=JSON.stringify(receipt)+"\n";
if(mode==="--write") writeFileSync(local("words.json"),out);
else assert.equal(out,normalized(local("words.json")));
