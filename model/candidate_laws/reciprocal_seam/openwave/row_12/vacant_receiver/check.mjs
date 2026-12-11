// Independently decode both electrodes and test whether matter conservation fixes the third.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
const read = p => readFileSync(new URL(p,import.meta.url));
const record = JSON.parse(read('readings.json'));
const data = JSON.parse(read('gates.json'));
const sha = b => createHash('sha256').update(b).digest('hex');
assert.equal(sha(read('../../../runs/level202-r7904/manifest.json')),data.manifest_sha256);
assert.equal(sha(read('PROTOCOL.md')),record.protocol_sha256);
function histogram(values) {
  const out={}; for (const v of values) out[v]=(out[v]??0)+1; return out;
}
const unit=Array.from(new Set(data.banks.weak_unit.map(([a,s,b,t,u,v])=>{
  assert.equal(u+v,0); return Math.abs(v);
}))).sort((a,b)=>a-b);
assert.deepEqual(unit,[0,3]);
const steps=bank=>bank.map(([, , , ,a,b,c,d,e,f])=>{
  assert.deepEqual([a+d,b+e,c+f,c-a,f-d],[0,0,0,0,0]); return d-e;
});
const training=steps(data.banks.vacant_receiver), held=steps(data.banks.held_singles);
const scale=x=>x%unit[1]===0?String(x/unit[1]):`${x}/${unit[1]}`;
assert.deepEqual(histogram(training.map(scale)),record.vacancy_charge_in_weak_units);
assert.deepEqual(histogram(held.map(scale)),record.held_steps_in_weak_units);
const levels=[...new Set(training)];
const forecast=new Set(levels.flatMap(a=>levels.map(b=>a-b)));
assert.deepEqual([...new Set(held)].sort((a,b)=>a-b),[...forecast].sort((a,b)=>a-b));
assert.equal(held.filter(x=>x%unit[1]!==0).length,252);
const ldc=resolve(process.argv[2]??fileURLToPath(new URL('../../../../../../../large-defect-collider/',import.meta.url)));
const wasm=readFileSync(resolve(ldc,'docs/LSS/engine/lss.wasm'));
assert.equal(sha(wasm),'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const field=resolve(ldc,'docs/LSS/electric-field.js');
assert.equal(sha(readFileSync(field)),'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const {materialTerms}=await import(pathToFileURL(field));
const colour = s=>Number(s>=1 && s<=3);
let columns=0;
for(const op of ['withhold','repair','exchange']) for(let a=0;a<7;a++) for(let b=0;b<7;b++) {
  columns++;
  for(const term of materialTerms(kernel,op,a,b)) {
    assert.equal(colour(a)+colour(b),colour(term.left)+colour(term.right));
    const carried=colour(term.left)-colour(a);
    if(op!=='exchange') assert.equal(carried,0);
    // E in sixths of the weak unit. Remove one sixth from each colour;
    // every strict repair and every weak-only calibration still has the same current.
    const q=s=>2*kernel.electric_charge_thirds(s)-colour(s);
    assert.equal(q(term.left)-q(a),2*term.changeThirds-carried);
    assert.equal(q(term.left)+q(term.right),q(a)+q(b));
  }
}
assert.equal(columns,147);
console.log('Verified 531 held transfers from facing electrodes. All 147 native columns conserve colour number; the changed colour normalization preserves the weak calibration and every primary flux shift.');
