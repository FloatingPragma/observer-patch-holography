// From the RER checkout run: node model/candidate_laws/reciprocal_seam/openwave/row_12/verify_blind_winding.mjs ../large-defect-collider
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve, join} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2]);
const read = name => readFileSync(new URL(name, import.meta.url));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const pinned = JSON.parse(readFileSync(join(base,'docs/LSS/data/excitations/level202-r7904-field-response-panel.json')));
const js = join(base,'docs/LSS/electric-field.js');
const binary = readFileSync(join(base,'docs/LSS/engine/lss.wasm'));
assert.equal(sha(readFileSync(js)),pinned.field_reader_sha256);
assert.equal(sha(binary),pinned.kernel_sha256);
const {ElectricField, rational, showFraction} = await import(pathToFileURL(js));
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const pred = JSON.parse(read('blind-winding-prediction.json'));
assert.equal(sha(read('blind-winding-protocol.json')),pred.protocol_sha256);
assert.equal(sha(read('blind-endpoint-predictions.json')),pred.selection_sha256);
const raw = JSON.parse(read('blind-winding-field.json'));

// Reconstruct the signed meter from the separately deposited calibration and counts.
const library = JSON.parse(read('submission_preparation/data/calibration-and-chart.json'));
function numberHex(s) {
  const [mantissa,exponent] = s.split('p');
  const sign = mantissa.startsWith('-') ? -1 : 1;
  const [left, right=''] = mantissa.replace(/^[-+]?0x/,'').split('.');
  return sign * (parseInt(left,16) + (parseInt(right,16)||0)/16**right.length) * 2**Number(exponent);
}
const weights=library.charge_calibration.signed_weights_hex.map(numberHex);
const pulse=numberHex(library.charge_calibration.sine_of_pulse_angle_hex);
const words=new Map([[-3,5],[0,4],[1,1]]);
function fraction(s) {
  const [n,d='1']=s.split('/'); return rational(BigInt(n), BigInt(d));
}
function verify(r) {
  assert.equal(r.prediction_sha256,sha(read('blind-winding-prediction.json')));
  assert.equal(r.protocol_sha256,pred.protocol_sha256);
  for (const [kind,exp] of Object.entries(r.cases)) {
    const w=pred.witnesses[kind], [a,b]=[w.source_row,w.receiver_row];
    const [qa,qb]=w.before_material_thirds;
    const detector=exp.material_detector, n=detector.shots_per_port;
    const radius=Math.sqrt(2*Math.log(2*8/.01)*weights.reduce((s,v)=>s+v*v,0)/n)/pulse;
    assert.ok(Math.abs(2*radius-detector.owner_difference_radius_99)<1e-8);
    for(const [side,owned] of Object.entries(detector.owners)) {
      const numbers=[];
      for(const [stage,expected] of Object.entries(owned.stages)){
        assert.equal(expected.counts.length,12);
        assert.ok(expected.counts.every(c=> Number.isInteger(c) && 0<=c && c<=n));
        const reconstructed=weights.reduce((s,v,i)=>s+v*(2*expected.counts[i]/n-1),0)/pulse;
        assert.ok(Math.abs(reconstructed-expected.charge_over_e)<1e-8);
        const starting=side==='source' ? qa : qb, arriving=side==='source' ? qb : qa;
        assert.ok(Math.abs(reconstructed-(stage==='opening' ? starting : arriving)/3)<radius);
        numbers.push(reconstructed);
      }
      assert.ok(Math.abs((numbers[1]-numbers[0])-owned.owner_charge_over_e)<1.2e-8);
    }
    for(const [i,apt] of exp.apertures.entries()) {
      const faces=w.face_apertures[i], es=apt.edges, inverse = es.map(([u,v],k)=>[u,v,fraction(apt.same_charge_curl_free_thirds[k])]);
      const readVector=f=>es.map(([u,v])=>showFraction(f.read(u,v)));
      for(const sample of apt.settings){
        const active=new ElectricField(es,faces), dress=new ElectricField(es,faces,inverse);
        const stocks=new Map([[BigInt(a),words.get(qa)],[BigInt(b),words.get(qb)]]);
        active.compare(kernel,'exchange',stocks,a,b,0);
        assert.equal(kernel.electric_charge_thirds(stocks.get(BigInt(a))),qb);
        assert.equal(kernel.electric_charge_thirds(stocks.get(BigInt(b))),qa);
        assert.deepEqual(readVector(active),apt.opening_field_thirds.map(String));
        const h=fraction(sample.step);
        for(let ix=0;ix<Number(h.d);ix++){ active.step(h); dress.step(h); }
        const v=readVector(active);
        assert.deepEqual(v,sample.all_seams_thirds);
        assert.equal(showFraction(active.read(a,b)),sample.booked_edge_thirds);
        assert.equal(v.filter(s=>s!=='0').length,sample.nonzero_seams);
        assert.equal(v.every((x,k)=>x===String(apt.opening_field_thirds[k])),sample.matches_parked_opening);
        const squared = v.map(s=>{const q=fraction(s);return (Number(q.n)/Number(q.d))**2;});
        const total=squared.reduce((s,x)=>s+x,0);
        if (total) {
          const off=squared.filter((_,k)=>apt.opening_field_thirds[k]===0).reduce((s,x)=>s+x,0)/total;
          assert.ok(Math.abs(off-sample.off_opening_electric_square_fraction)<1e-8);
        } else assert.equal(sample.off_opening_electric_square_fraction,null);
        assert.deepEqual(readVector(dress),apt.same_charge_curl_free_thirds);
        for(const [label,cells] of Object.entries(w.regions)){
          const expected=fraction(sample.enclosing_turns[label]);
          const signed=showFraction(rational(3n*expected.n, expected.d));
          assert.equal(showFraction(active.enclosed(cells)),signed);
          assert.equal(showFraction(dress.enclosed(cells)),signed);
          assert.equal(w.predicted_turns_after_booking[label],sample.enclosing_turns[label]);
        }
        for(let ix=0;ix<Number(h.d);ix++) active.step(h,true);
        active.compare(kernel,'exchange',stocks,a,b,0);
        assert.ok(readVector(active).every(x=>x==='0'));
        assert.deepEqual([...stocks.values()],[words.get(qa),words.get(qb)]);
      }
    }
  }
}
verify(raw);
for (const mutate of [
  r=>{r.cases.fractional.apertures[0].settings[0].enclosing_turns.source='-1/3';},
  r=>{r.cases.fractional.apertures[0].settings[0].all_seams_thirds[0]='77';},
  r=>{r.cases.fractional.apertures[2].settings[0].off_opening_electric_square_fraction=0;},
  r=>{r.cases.fractional.material_detector.owners.source.stages.opening.counts[0]=0;},
  r=>{r.cases.zero.apertures[0].settings[0].booked_edge_thirds='1';}
]) {
  const bad=structuredClone(raw);
  mutate(bad);
  assert.throws(()=>verify(bad),'Corrupted record passed');
}
console.log('LDC JS/WASM replicated every seam, material estimate, dressing, held-out turn and inverse; five corruptions rejected.');
