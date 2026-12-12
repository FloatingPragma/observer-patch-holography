// Run the booked writes, one area-weighted step and a separate local guard.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2]);
const names = ['sphere-field.js','electric-field.js','native-settlement.js',
  'native-preparation.js','whole-sphere.js','sphere-frame.js','causal-set.js',
  'sphere-geometry.js','engine/lss.wasm'];
const h = createHash('sha256');
for (const name of names) h.update(name).update('\0').update(readFileSync(resolve(base,name)));
const engine = h.digest('hex');
assert.equal(engine,'42e4b0ffea1c43c65ebbee770873c1133e9518fd65a7cae56697bdb60a0a08c8');
const {SphereField} = await import(pathToFileURL(resolve(base,names[0])));
const {ElectricField,materialTerms,rational,showFraction} = await import(pathToFileURL(resolve(base,names[1])));
const kernel = (await WebAssembly.instantiate(readFileSync(resolve(base,names.at(-1))))).instance.exports;
const {chart,sites} = JSON.parse(readFileSync(0,'utf8'));
const [a,hp,b,c,u,v] = sites.map(BigInt);
const links = [[a,hp],[a,b],[b,c],[b,u],[c,v]];

// A matched material copy is probed before any field step. Keep all strict
// outcomes together as refusals. Only a quiet result permits the test exchange.
function probe(bank,x,blank) {
  assert.equal(bank.get(blank),0);
  const terms = materialTerms(kernel,'repair',bank.get(x),0);
  assert.equal(terms.reduce((s,t)=>s+t.amplitudeHalves**2,0),4);
  if (terms.every(t=>t.collar!==null)) {
    for (const [j,t] of terms.entries()) {
      const gate = new ElectricField([[x,blank]]);
      assert.deepEqual(gate.compare(kernel,'repair',new Map(bank),x,blank,j).term,t);
    }
    return null;
  }
  const gate = new ElectricField([[x,blank]]);
  const copy = new Map(bank);
  assert.equal(gate.compare(kernel,'repair',copy,x,blank,0).term.collar,null);
  assert.deepEqual(copy,bank);
  const hit = gate.compare(kernel,'exchange',copy,x,blank,0);
  assert.equal(hit.outward.n,-hit.peer.n);
  assert.equal(gate.compare(kernel,'exchange',copy,x,blank,0).outward.n,0n);
  assert.deepEqual(copy,bank);
  return Number(hit.outward.n);
}

const taps = [3,4,5,6];
const reciprocal = { ...chart, left:[...chart.left], right:[...chart.right] };
for (const i of taps)
  [reciprocal.left[i],reciprocal.right[i]] = [chart.right[i],chart.left[i]];

function read(name,branch) {
  const bank = new Map([[a,6],[hp,0],[b,name==='reversed'?5:0],[c,0],[u,0],[v,0]]);
  const field = new ElectricField(links);
  field.compare(kernel,name==='double'?'withhold':'repair',bank,a,hp,branch);
  const order = {park:[],one:[1],reversed:[2,1]}[name] ?? [1,2];
  for (const j of order) field.compare(kernel,'exchange',bank,...links[j],0);
  const writes = links.slice(0,3).map(([x,y])=>{
    assert.equal(field.read(x,y).n,-field.read(y,x).n);
    return Number(field.read(x,y).n);
  });
  if (process.argv[3] === '--rest') {
    // Both rims touching B→C, at the original placement and after one wait.
    const sides = [chart.left[2],chart.right[2]];
    const sample = f => sides.map(i=>showFraction(f.circulation(i)));
    const e0 = chart.left.map((_,i)=>rational(writes[i]??0));
    const launch = new SphereField(chart).load(e0);
    const wait = new SphereField(chart).load(e0).step();
    const back = new SphereField(chart).load(e0).step(rational(1,3),true);
    assert.deepEqual(sample(back),sample(launch));
    return {writes, sides, before:sample(launch), after:sample(wait)};
  }
  // The first three oriented seams carry the writes. The next four are listeners.
  const start = chart.left.map((_,i)=>rational(writes[i]??0));
  const step = topology => {
    const free = new SphereField(topology).load(start);
    free.step(rational(1,3));
    return taps.map(i=>rational(free.E[i],free.den));
  };
  const readings = step(chart);
  assert.deepEqual(step(reciprocal),readings.map(x=>rational(-x.n,x.d)));
  const increments = readings.map(showFraction);
  const probes = [probe(bank,b,u),probe(bank,c,v)];
  return {writes,increments,probes,farGuard:probes[1]===null?'strict':'quiet',
          tags:probes.filter(x=>x===3).length,restEnergy:null};
}

if (process.argv[3] === '--supplier') {
  const {supplier} = await import('./supplier.mjs');
  const orders = supplier({kernel,chart,links,materialTerms,ElectricField,SphereField,
                           probe,rational,showFraction});
  console.log(JSON.stringify({engine,orders}));
} else {
  const arms = {};
  for (const name of ['park','upper','one','two','reversed','double']) {
    const terms = materialTerms(kernel,name==='double'?'withhold':'repair',6,0);
    const paths = terms.flatMap((t,i)=>t.left===({upper:4,double:6}[name]??5)?[read(name,i)]:[]);
    assert.equal(paths.length,name==='double'?1:2);
    assert.deepEqual(paths[0],paths.at(-1));
    arms[name] = paths[0];
  }
  console.log(JSON.stringify({engine,arms}));
}
