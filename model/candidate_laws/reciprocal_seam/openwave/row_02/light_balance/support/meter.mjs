// One last-swap reading per fresh copy, with all earlier swaps parked.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2], 'docs/LSS');
function checked(file, digest) {
  const data = readFileSync(resolve(base,file));
  assert.equal(createHash('sha256').update(data).digest('hex'), digest, file);
  return data;
}
const wasm = checked('engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField,rational:R,showFraction:show,materialTerms} =
  await import(pathToFileURL(resolve(base,'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {A,B,H,remove,plans,stocks,charts} = JSON.parse(readFileSync(0,'utf8'));
const add = (a,b) => R(a.n*b.d + b.n*a.d, a.d*b.d);
const sub = (a,b) => R(a.n*b.d - b.n*a.d, a.d*b.d);
const work = field => [...field.seams.values()].reduce((s,x) =>
  add(s,R(x.n*x.n,36n*x.d*x.d)), R(0));

// Separate stationary preparations. The blank removes the balanced group.
function stationary({links,faces,blank_links}, blank) {
  const initial = links.map(([x,y,f],i) => [x,y,R(...(blank ? blank_links[i] : f).split('/'))]);
  const field = new ElectricField(links,faces,initial);
  for (const x of new Set(faces.flat())) {
    const label = blank && remove.includes(x) ? 0 : stocks[x] ?? 0;
    if (x === H) assert.equal(label,4);
    assert.deepEqual(field.enclosed([x]),R([0,1,1,1,0,-3,-3][label]));
  }
  field.step(R(1,3));
  assert.deepEqual([...field.seams.values()],initial.map(x=>x[2]));
  for (const f of field.faces.values()) assert.equal(f.magnetic.n,0n);
  return work(field);
}
const openings = charts.map(c => {
  const full = stationary(c,false), blank = stationary(c,true);
  return [full,blank,sub(full,blank)].map(show);
});

function compare({links,faces}, path, carrier, early = null) {
  const initial = links.map(([x,y,f]) => [x,y,R(...f.split('/'))]);
  const field = new ElectricField(links,faces,initial);
  const labels = new Map(Object.entries(stocks).map(([x,s]) => [BigInt(x),s]));
  labels.set(BigInt(A),carrier);
  if (carrier === 6) labels.set(BigInt(H),0); // restore the original precursor
  const start = new Map(labels);
  const move = ([x,y]) => {
    const r = field.compare(kernel,'exchange',labels,x,y,0);
    assert.equal(r.term.amplitudeHalves,2);
    assert.deepEqual(r.peer,R(-r.outward.n,r.outward.d));
    return r;
  };
  const [x,y] = path.at(-1);
  const opening = field.read(x,y);
  const stage = path.slice(0,-1).map(s => move(s).term.changeThirds);
  if (early !== null) {
    if (early) assert.equal(move([x,y]).term.changeThirds,1);
    field.step(R(1,3));
    if (!early) assert.equal(move([x,y]).term.changeThirds,1);
    return {face:[...field.faces.values()].map(f=>show(f.magnetic)),end:[...labels.values()]};
  }
  const before = work(field);
  const r = move([x,y]);
  assert.deepEqual(opening,r.prior);
  assert.equal(r.term.changeThirds,1);
  const bill = show(sub(work(field),before));
  for (const link of path.toReversed()) move(link);
  assert.deepEqual(labels,start);
  assert.deepEqual([...field.seams.values()],initial.map(x=>x[2]));
  return {stage, before:show(opening), after:show(r.outward), bill};
}

const records = charts.map(chart => plans.map(path => {
  const single = compare(chart,path,5), double = compare(chart,path,6);
  assert.deepEqual(single,double);
  const early = compare(chart,path,5,true), late = compare(chart,path,5,false);
  const de = compare(chart,path,6,true), dl = compare(chart,path,6,false);
  assert.deepEqual(early.end,late.end);
  assert.deepEqual(de.end,dl.end);
  assert.deepEqual(early.face,de.face);
  assert.deepEqual(late.face,dl.face);
  return {...single,early:early.face,late:late.face};
}));
// The destructive probe has its own copy. A double splits on the vacancy.
assert.equal(stocks[B],0);
const probe = [5,6].map(s => materialTerms(kernel,'repair',s,0));
assert.deepEqual(probe.map(p=>p.length),[1,4]);
console.log(JSON.stringify({records,probe,static:openings}));
