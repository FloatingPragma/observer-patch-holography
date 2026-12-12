// Two passes. Use only the returned matter and amplitudes to form the
// comparison. Open the electrode only after freezing the prediction.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath} from 'node:url';
const ldc = process.argv[2] ?? fileURLToPath(new URL('../../../../../../../large-defect-collider/',import.meta.url));
const wasm = readFileSync(resolve(ldc, 'docs/LSS/engine/lss.wasm'));
const sha256 = createHash('sha256').update(wasm).digest('hex');
assert.equal(sha256,'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const stocks = Array.from({length:7},(_,i)=>i);
const singles = stocks.slice(1,6);
const strict = new Set();
const n = (code,a,b) => kernel.electric_term_count(code,a,b);
const read = (code,a,b,arm,field) => kernel.electric_term_value(code,a,b,arm,field);
for(let j=0; j<n(0,0,6); j++) {
  for (const field of [0,1]) strict.add(read(0,0,6,j,field));
}
assert.deepEqual([...strict].sort(),[4,5]);
const other = singles.filter(i=>!strict.has(i));
const weakLower = 5; // The negative weak calibration, independently of all other stocks.
const fringe = stocks.map(a => stocks.map(b => {
  assert.equal(n(1,a,b),1);
  const [x,y,k,coin] = [0,1,2,3].map(f=>read(1,a,b,0,f));
  assert.deepEqual([x,y,k,coin],[b,a,2,-1]);
  // <idle|exchange> on sharp entries. An unequal ordered material pair
  // already gives orthogonality, regardless of its electrode.
  return x===a && y===b ? k/2 : 0;
}));
const denom = other.length;
const score = Object.freeze(fringe.map(row=>other.reduce((t,i)=>t+row[i],0)-denom*row[weakLower]));
assert.equal(score[0],0);
assert.equal(score[4],0);
assert.equal(score[5],-denom);
// The two-load antisymmetric weak pair extends the one-stock comparison additively.
const extended = Object.freeze([...score.slice(0,6),score[4]+score[5]]);
// Widen the scope after forming the comparison. Test every native term.
let arms=0, changed=0;
for (const op of [0,1,2]) for(const a of stocks) for(const b of stocks) {
  for (let j=0;j<n(op,a,b);j++) {
    const [x,y,k,step]=[0,1,2,5].map(f=>read(op,a,b,j,f));
    assert.ok(k!==0);
    assert.equal(extended[x]+extended[y],extended[a]+extended[b]);
    assert.equal(3*(extended[x]-extended[a]),step*denom);
    if(op===1 && a===b) assert.equal(step,0);
    if (other.includes(a)!==other.includes(x)) {
      changed++;
      assert.equal(op,1);
    }
    arms++;
  }
}
console.log(JSON.stringify({wasm_sha256:sha256,fringe,strict_members:[...strict].sort(),complement:other,
  signed_numerators:score,weak_scale:denom,including_weak_exterior:extended,ordered_columns:3*stocks.length**2,
  checked_terms:arms,terms_changing_local_colour_count:changed}));
