import {readFileSync} from 'node:fs';
import assert from 'node:assert/strict';
import {ElectricField,materialTerms,rational,showFraction} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const json=name=>JSON.parse(readFileSync(new URL(name,import.meta.url)));
const wiring=json('collective-wiring.json'), report=json('collective-response.json');
const wasm=readFileSync(new URL('../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm',import.meta.url));
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const asFraction=x=>rational(...x.split('/').map(BigInt));
const add=(a,b)=>rational(a.n*b.d+b.n*a.d,a.d*b.d);
const minus=(a,b)=>add(a,rational(-b.n,b.d));
const edges=wiring.edges.map(e=>[e.a,e.b]);
const source=wiring.source;
const starts=edges.map(([a,b],i)=>{
  const transverse=asFraction(report.empty_divergence_free_initial_flux_thirds[i]);
  const gradient=asFraction(report.charged_postbirth_static_flux_thirds[i]);
  return add(add(gradient,transverse),rational(a===source.a&&b===source.b?-source.outward:0));
});
const initialStocks=new Map(edges.flat().map(a=>[BigInt(a),0]));
initialStocks.set(BigInt(source.b),6);
for(const p of report.calibrated_charge_reference_sites)initialStocks.set(BigInt(p),1);
const make=(values)=>new ElectricField(edges,wiring.faces,edges.map(([a,b],i)=>[a,b,values[i]]));
const alternatives=materialTerms(kernel,'repair',0,6), branches=alternatives.map((term,i)=>[term,i]).filter(([term])=>term.changeThirds===source.outward);
assert.equal(branches.length,2);
assert.equal(branches.reduce((n,[t])=>n+t.amplitudeHalves**2,0),2);
for(const [term,index] of branches){
  assert.deepEqual([term.left,term.right],[5,4]);
  const field=make(starts), stocks=new Map(initialStocks);
  field.compare(kernel,'repair',stocks,source.a,source.b,index);
  const empty=make(report.empty_divergence_free_initial_flux_thirds.map(asFraction));
  const vacant=new Map(edges.flat().map(a=>[BigInt(a),0]));
  const offset=report.charged_postbirth_static_flux_thirds.map(asFraction);
  for(const row of report.far_field_records){
    assert.deepEqual([...field.faces.values()].map(f=>showFraction(f.magnetic)),row.three_face_magnetic_readings_thirds);
    assert.deepEqual([...empty.faces.values()].map(f=>showFraction(f.magnetic)),row.three_face_magnetic_readings_thirds);
    for(const [i,[a,b]] of edges.entries()){
      assert.deepEqual(minus(field.read(a,b),empty.read(a,b)),offset[i]);
      const real=field.compare(kernel,'repair',stocks,a,b,0);
      const noMatter=empty.compare(kernel,'repair',vacant,a,b,0);
      assert.equal(real.term.collar,null);
      assert.equal(noMatter.term.collar,null);
      assert.equal(real.term.changeThirds,0);
      assert.equal(noMatter.term.changeThirds,0);
    }
    field.step();empty.step();
  }
}
console.log('Independently replayed both compatible birth coins, each face, all 16 seams and every ordinary-matter contact through 19 read lags.');
