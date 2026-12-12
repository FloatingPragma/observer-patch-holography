// Exact changed-writer check. Compare the full parked five-word instrument,
// including blank and ancillary records. No ideal code gate is used.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL,fileURLToPath} from 'node:url';
import {execFileSync} from 'node:child_process';

// First verify the source pins and single-comparison controls.
const collider = process.argv[2];
const run = execFileSync(process.execPath, [
  fileURLToPath(new URL('replay.mjs',import.meta.url)),collider,
]);
assert.ok(run.equals(readFileSync(new URL('readings.json',import.meta.url))));
const root = resolve(collider,'docs/LSS');
const kernel = (await WebAssembly.instantiate(readFileSync(resolve(root,'engine/lss.wasm')))).instance.exports;
const load = path => import(pathToFileURL(resolve(root,path)));
const {materialTerms} = await load('electric-field.js');
const {Mat,Num,ORIENTATIONS,compiledRead} = await load('work-bay.js');
const {strictOnlyBay,strictColumnEcho,certifyBay,phaseGate} = await load('bay-census.js');

// Reconstruct from the material kernel. Raw unit = 1/12 of the parent.
// No sorting by charge. Match the orthogonal words by coin and stocks.
function compare(orientation,f,k) {
  const [a,b] = ORIENTATIONS[orientation];
  const q = new Map([[0,0],[6,-12],[4,0-k],[5,k-12]]);
  const delta = (l,r,u,v) => {
    const change = q.get(u)-q.get(l);
    assert.equal(change,q.get(r)-q.get(v));
    return change;
  };
  const exchange = ([coin,collar,l,r,z]) => {
    const terms = materialTerms(kernel,'exchange',l,r);
    assert.equal(terms.length,1);
    const [{left:u,right:v,amplitudeHalves:h}] = terms;
    assert.deepEqual([u,v,h],[r,l,2]);
    return [coin,collar,u,v,z+delta(l,r,u,v)];
  };
  const terms = materialTerms(kernel,'repair',a,b);
  assert.equal(terms.length,4);
  const outputs = terms.map(t=>[t.coin,t.collar,t.left,t.right,f+delta(a,b,t.left,t.right)]);
  const weak = outputs.map(w=>w[2]);
  const X = new Mat(5,5).set(0,0,Num.of(1)), W = new Mat(4,1);
  const before = [0], after = [0]; // Written-sector exchange leaves blank parked.
  const V = new Mat(5,2);
  outputs.forEach((w,i)=>{
    const s = exchange(w);
    assert.deepEqual(exchange(s),w);
    const j = outputs.findIndex(v=>v.every((x,t)=>x===s[t]));
    assert.ok(j>=0);
    X.set(1+j,1+i,Num.of(1));
    W.set(i,0,new Num(BigInt(terms[i].amplitudeHalves),0n,2n));
    before.push(w[4]-f);
    after.push(s[4]-f);
    // The code order is set by the preparation (formerly vacant end).
    V.set(i+1,w[a===0?2:3]===4?0:1,new Num(0n,1n,2n));
  });
  assert.ok(X.mul(X).equals(Mat.eye(5)));
  const F = Mat.diag(before.map((z,i)=>Number(Math.abs(z)<=Math.abs(after[i]))));
  const single = Mat.diag(before.map(z=>Number(z===0)));
  const G = Mat.diag([1,0,0,0,0]);
  const base = {orientation,pair:[a,b],inputs:[[a,b,f]],incomingFlux:f,
    dims:{blank:1,written:4,echo:5},outputs,W,G,V,F};
  const {J,Q,beta} = strictColumnEcho(base);
  const trial = {...base,J,Q,blank:G,blankQ:Q,birth:beta.mul(beta.t()),S:V.t().mul(X).mul(V)};
  const native = strictOnlyBay({kernel,orientation,incomingFlux:f/4});
  assert.deepEqual(outputs.map(w=>w.slice(0,4)),native.outputs.map(w=>w.slice(0,4)));
  assert.equal(weak.filter(w=>w===4).length,2);
  assert.equal(native.F.equals(single),k===0);
  assert.equal(F.equals(native.F),k<6);
  if (k>=6) return {orientation,k,before,after,matched:false};
  for (const name of ['W','J','V','F','G','Q','S','birth']) {
    assert.ok(trial[name].equals(native[name]),name);
  }
  for (const read of ['flux','phase']) {
    for (const reset of [true,false]) {
      assert.ok(compiledRead(trial,read,{reset}).equals(compiledRead(native,read,{reset})));
    }
  }
  for (const angle of ['pi/4','pi/2']) {
    const aGate = phaseGate(trial,angle), bGate = phaseGate(native,angle);
    for (const port of ['R','published']) assert.ok(aGate[port].equals(bGate[port]));
  }
  const proof = certifyBay(trial);
  assert.deepEqual(proof,certifyBay(native));
  return {orientation,k,before,after,matched:true,
    selectiveUnits:proof.selectiveUnits,spectatorUnits:proof.spectatorUnits};
}

const cases = [];
for (const orientation of Object.keys(ORIENTATIONS)) {
  for (const k of [0,3,6,9]) {
    const row = compare(orientation,0,k);
    for (const f of [-12,12]) assert.deepEqual(compare(orientation,f,k),row);
    cases.push(row);
  }
}
console.log(JSON.stringify({openings:[-12,0,12],cases},null,2));
