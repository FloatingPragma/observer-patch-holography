// Query only weak strict and centre-exchange columns. Never query a colour column.
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import assert from 'node:assert/strict';

const root = process.argv[2] ?? fileURLToPath(new URL('../../../../../../../large-defect-collider/',import.meta.url));
const bytes = readFileSync(resolve(root, 'docs/LSS/engine/lss.wasm'));
const sha = createHash('sha256').update(bytes).digest('hex');
assert.equal(sha,'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const k = (await WebAssembly.instantiate(bytes)).instance.exports;
const calls = [];
function column(op,a,b) {
  assert.ok([0,4,5,6].includes(a) && [0,4,5,6].includes(b));
  calls.push([op,a,b]);
  return Array.from({length:k.electric_term_count(op,a,b)},(_,j)=>{
    const read = i=>k.electric_term_value(op,a,b,j,i);
    return {a:read(0),b:read(1),amp:read(2),coin:read(3),collar:read(4),pulse:read(5)};
  });
}
const write=[column(0,6,0),column(0,0,6)];
const swap=new Map();
for(const a of [4,5]) for(const b of [4,5]) {
  const [x]=column(1,a,b);
  assert.deepEqual([x.a,x.b,x.amp],[b,a,2]);
  swap.set([a,b].join(),x.pulse);
}
const e=Math.abs(swap.get('4,5'));
assert.ok(e>0);
const alternatives=[];
for(const first of [0,1]) for(const second of [0,1]) {
  for(const x of write[first]) for(const y of write[second]) {
    const labels=[x.a,x.b,y.a];
    const delta=labels.map(a=>labels.map(b=>swap.get([b,a].join())));
    const support=delta.length;
    const numerators=delta.map(row=>y.pulse+row.reduce((a,b)=>a+b,0));
    assert.equal(numerators.reduce((a,b)=>a+b,0),support*y.pulse);
    for(const [i,v] of numerators.entries()) for(const [j,w] of numerators.entries())
      assert.equal(v-w,support*delta[i][j]);
    alternatives.push({first,second,labels,probe:y.b,coins:[x.coin,y.coin],collars:[x.collar,y.collar],
      amplitude_quarters:x.amp*y.amp,opening:[x.pulse,-x.pulse,y.pulse],total:y.pulse,
      contrasts:delta,numerators,denominator:e*support});
  }
}
console.log(JSON.stringify({wasm_sha256:sha,queries:calls,unit:e,alternatives}));
