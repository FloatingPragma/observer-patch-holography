// A fresh heralded comparison on the trivalent star. Each route uses the released exchange columns.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { parseArgs } from 'node:util';

const { values } = parseArgs({ options: { ldc: {type:'string'}, write: {type:'boolean'} } });
const local = name => new URL(name, import.meta.url);
const root = resolve(values.ldc ?? fileURLToPath(local('../../../../../../../large-defect-collider/')));
const wasm = readFileSync(resolve(root, 'docs/LSS/engine/lss.wasm'));
const reader = resolve(root, 'docs/LSS/electric-field.js');
const hash = data => createHash('sha256').update(data).digest('hex');
const pins = JSON.parse(readFileSync(local('../../row_12/closed_components/native-columns.json')));
assert.equal(hash(wasm), pins.wasm_sha256);
assert.equal(hash(readFileSync(reader)), pins.reader_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const { materialTerms } = await import(pathToFileURL(reader));

const permutations = [[1,2,3],[2,1,3],[1,3,2],[3,2,1],[2,3,1],[3,1,2]];
function sign(sequence) {
  const inversions = sequence.flatMap((value,i) => sequence.slice(i+1).filter(next => next < value)).length;
  return (-1)**inversions;
}
function bookedRoute(tips, order) {
  const stocks = [5,...tips];
  const labels = [0,1,2,3];
  const field = [0,0,0];
  for (let k=1;k<=3;k++) {
    const other = labels.indexOf(order[k-1]);
    if (other===k) continue;
    for (const arm of [k,other,k]) {
      const [term] = materialTerms(kernel,'exchange',stocks[0],stocks[arm]);
      assert.equal(term.amplitudeHalves,2);
      assert.equal(term.collar,null);
      [stocks[0],stocks[arm]] = [term.left,term.right];
      field[arm-1] += term.changeThirds;
      [labels[0],labels[arm]]=[labels[arm],labels[0]];
    }
  }
  assert.deepEqual(stocks,[5,...order.map(i=>tips[i-1])]);
  assert.deepEqual(field,[0,0,0]);
  return stocks.slice(1).join('');
}
function project(ket) {
  const amplitudes = {};
  for (const [input,amplitude] of Object.entries(ket)) {
    for (const order of permutations) {
      const destination = bookedRoute([...input].map(Number),order);
      amplitudes[destination]=(amplitudes[destination]??0)+sign(order)*amplitude;
    }
  }
  return amplitudes; // integer numerator for 6 times the projector
}
const sphere = [];
let distinct=0, repeated=0;
for(let a=1;a<=3;a++) for(let b=1;b<=3;b++) for(let c=1;c<=3;c++) {
  const key = [a,b,c].join('');
  const output = project({[key]:1});
  const norm = Object.values(output).reduce((s,x)=>s+x*x,0);
  assert.equal(norm,new Set([a,b,c]).size===3?6:0);
  sphere.push(norm);
  if(norm) distinct++; else repeated++;
}
const antisymmetric = Object.fromEntries(permutations.map(p=>[p.join(''),sign(p)]));
const projected = project(antisymmetric);
for (const [key,val] of Object.entries(antisymmetric)) assert.equal(projected[key],6*val);
assert.equal(sphere.reduce((a,b)=>a+b,0),36);
const cohorts = Array.from({length:3},(_,kept)=>{
  const contexts={};
  for(const word of permutations) {
    const history=word.slice(1,1+kept).join('');
    (contexts[history]??=[0,0,0])[word[0]-1]++;
  }
  const success = Object.values(contexts).reduce((s,h)=>s+Math.max(...h),0);
  assert.equal(success,[2,3,6][kept]);
  return {retained_neighbours:kept,correct_of_six:success};
});
let quantumSwap=0, diagonalSwap=0;
for (const p of permutations) {
  const q=[p[1],p[0],p[2]];
  quantumSwap+=antisymmetric[p.join('')]*antisymmetric[q.join('')];
  diagonalSwap+=Number(p.join('')===q.join(''));
}
assert.equal(quantumSwap,-6); assert.equal(diagonalSwap,0);
const receipt={wasm_sha256:hash(wasm),reader_sha256:pins.reader_sha256,inputs:27,routes_per_input:6,
  zero_final_field_on_every_route:true, sharp_distinct_inputs:distinct, sharp_repeated_inputs:repeated,
  herald:{distinct:'1/6', repeated:'0',three_independent_mixed_colours:'1/27',true_singlet:'1',dephased_six_orders:'1/6'},
  independent_reference_recovery:cohorts, exchange_expectation:{singlet:-1,dephased_order_mixture:0}};
const file=local('colour-herald.json');
if(values.write) writeFileSync(file,JSON.stringify(receipt,null,2)+'\n');
else assert.deepEqual(receipt,JSON.parse(readFileSync(file)));
console.log(receipt);
