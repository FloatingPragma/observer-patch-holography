// Independent native WASM birth/probe columns and rational LDC field update.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {ElectricField,materialTerms,rational} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';
const kernel = (await WebAssembly.instantiate(readFileSync(new URL('../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm',import.meta.url)))).instance.exports;
const record = JSON.parse(readFileSync(new URL('field-source-threshold.json',import.meta.url)));
const [source,partner,receiver,probe] = record.matched_source_offsets;
const ring = record.loop.map((a,i) => [a,record.loop[(i+1)%record.loop.length]]);
const chains = record.balanced_reference_chains.map(path => path.slice(1).map((b,i) => [path[i],b]));
const edges = [...ring,...chains.flat()];
const units = v => Number(v.n)/Number(v.d)/3;
const readFraction = text => {const [n,d=1]=text.split('/'); return Number(n)/Number(d);};
function energy(field, loop) {
  const e = edges.map(edge=>units(field.read(...edge)));
  const c = ring.reduce((s,edge)=>s+units(field.read(...edge)),0);
  const b = units(field.faces.get(loop.join(',')).magnetic);
  return (e.reduce((s,v)=>s+v*v,0)+b*(b-c/3))/2;
}
for (const trial of record.arms) {
  for (const op of ['repair','exchange']) {
    const f = trial.initial_loop_flux_e;
    let mass = 0, work = 0;
    for (const branch of materialTerms(kernel,'repair',6,0).keys()) {
      const born = materialTerms(kernel,'repair',6,0)[branch];
      if (born.left!==4)continue;
      const blank = op==='repair';
      const probeTerms = materialTerms(kernel,'repair',6,blank?0:4);
      for (const i of probeTerms.keys()) {
        const prepared = ring.map(([a,b])=>[a,b,rational(3*f-(a===source&&b===partner?3:0))]);
        chains.forEach(path=>path.forEach(([a,b],j)=>prepared.push([a,b,rational(j-3)])));
        const field = new ElectricField(edges,[record.loop],prepared);
        const stocks = new Map(edges.flat().map(x=>[BigInt(x),0]));
        chains.forEach(path=>path.forEach(([,b],j)=>stocks.set(BigInt(b),j+1)));
        stocks.set(BigInt(source),6); stocks.set(BigInt(probe),6);
        field.compare(kernel,'repair',stocks,source,partner,branch);
        field.compare(kernel,op,stocks,source,receiver,0);
        field.step(rational(1,3));
        const before = energy(field,record.loop);
        assert.ok(Math.abs(before-readFraction(trial.complete_probe_input_field_energy))<1e-12);
        field.compare(kernel,'repair',stocks,probe,receiver,i);
        const prob = born.amplitudeHalves**2/2 * probeTerms[i].amplitudeHalves**2/4;
        work += prob*(energy(field,record.loop)-before); mass += prob;
      }
    }
    assert.equal(mass,1);
    const expected = op==='repair'?readFraction(trial.vacant_probe_mean_change):0;
    assert.ok(Math.abs(work-expected)<1e-12);
  }
}
console.log('Verified the six loaded-detector field-energy comparisons in native LDC WebAssembly.');
