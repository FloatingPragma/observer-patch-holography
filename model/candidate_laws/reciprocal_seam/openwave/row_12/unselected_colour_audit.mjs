// From the RER checkout run: node model/candidate_laws/reciprocal_seam/openwave/row_12/unselected_colour_audit.mjs ../large-defect-collider
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const ldc=resolve(process.argv[2] ?? '../large-defect-collider');
const read=name=>readFileSync(new URL(name,import.meta.url));
const hash=bytes=>createHash('sha256').update(bytes).digest('hex');
const all=JSON.parse(read('unselected-colour-exchange.json'));
const predictions=read('blind-endpoint-predictions.json');
assert.equal(hash(predictions),all.selection_matter_predictions_sha256);
const panel=JSON.parse(predictions);
assert.equal(panel.native_manifest_sha256,all.native_manifest_sha256);
assert.equal(hash(read('unselected-colour-protocol.json')),all.protocol_sha256);
const field=join(ldc,'docs/LSS/electric-field.js');
const wasm=readFileSync(join(ldc,'docs/LSS/engine/lss.wasm'));
const pins=JSON.parse(readFileSync(join(ldc,'docs/LSS/data/excitations/level202-r7904-field-response-panel.json')));
assert.equal(hash(wasm),pins.kernel_sha256);
assert.equal(hash(readFileSync(field)),pins.field_reader_sha256);
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const {materialTerms}=await import(pathToFileURL(field));
const eligible=[];
let basisTests=0;
function auditGate(a,b) {
  const quiet=materialTerms(kernel,'repair',a,b);
  assert.equal(quiet.length,1);
  const q=quiet[0];
  assert.deepEqual([q.left,q.right,q.collar,q.changeThirds,q.amplitudeHalves],[a,b,null,0,2]);
  // The identity amplitude and absence of identifying flux/collar preserve coherences by linearity.
  assert.equal(materialTerms(kernel,'withhold',a,b)[0].changeThirds,0);
  basisTests++;
}
const words=q=>q===1?[1,2,3]:q===0?[4]:q===-3?[5]:[];
assert.equal(all.blind_apertures.length,panel.admissions.length);
for (const [i,booking] of panel.admissions.entries()) {
  const sites=[booking.source,booking.receiver], prediction=all.blind_apertures[i];
  const {row:origin}=booking.source;
  assert.deepEqual(prediction.rows,sites.map(s=>s.row));
  assert.deepEqual(prediction.offset_keys,sites.map(s=>s.key));
  assert.deepEqual(prediction.mouths,sites.map(s=>s.gate_port));
  assert.deepEqual(prediction.lower_ports,sites.map(s=>s.lower_weak_port));
  assert.deepEqual(prediction.colour_ports,sites.map(s=>s.colour_ports.slice().sort((a,b)=>a-b)));
  assert.equal(prediction.expected_receiver_transfer_thirds,booking.predicted_receiver_change_thirds);
  for (const site of sites) {
    for (const [a,b] of panel.local_icosahedron_edges) {
      if(site.colour_ports.includes(a) && site.colour_ports.includes(b))
        eligible.push({booking_origin:origin,sites:[[site.row,a],[site.row,b]],gate:'within_owner'});
    }
  }
  if(booking.gate_charges_thirds.every(q=>q===1))
    eligible.push({booking_origin:origin,sites:sites.map(s=>[s.row,s.gate_port]),gate:'mutual_native_booking'});
  for(const a of words(booking.gate_charges_thirds[0])) for(const b of words(booking.gate_charges_thirds[1]))auditGate(a,b);
}
assert.deepEqual(eligible,all.blind_colour_pairs);
for(const a of [1,2,3]) for(const b of [1,2,3]) {
  auditGate(a,b);
  const [swap]=materialTerms(kernel,'exchange',a,b);
  assert.deepEqual([swap.left,swap.right,swap.changeThirds,swap.amplitudeHalves],[b,a,0,2]);
}
const labels=Object.keys(all.records), readers=['swap_parity','casimir_sector','local_coincidence'];
assert.equal(all.family_size,2*labels.length*readers.length);
const stats={};
const close=(a,b)=>assert.ok(Math.abs(a-b)<6e-9,'rounded estimate/interval mismatch');
for(const label of labels) {
  const observed={};
  for(const kind of readers) {
    const r=all.records[label][kind], n=r.admitted;
    assert.equal(r.offered,r.refused+n);
    const radius=n=>Math.sqrt(Math.log(2*all.family_size/all.family_error)/(2*n));
    const admiss=n/r.offered, ea=radius(r.offered);
    close(r.admission_99[0],Math.max(0,admiss-ea)); close(r.admission_99[1],Math.min(1,admiss+ea));
    if(!n) { assert.equal(label,'control_blank'); continue; }
    let p,k=1;
    if(kind==='local_coincidence') {
      const bins=r.local_home_peer_counts_by_basis;
      assert.equal(bins.length,4);
      for(const b of bins)assert.ok(b.length===9 && b.every(x=>Number.isSafeInteger(x)&&x>=0));
      const raw=bins.reduce((s,b)=>s+b[0]+b[4]+b[8],0);
      assert.equal(raw,r.equal_clicks);
      assert.equal(bins.flat().reduce((s,x)=>s+x,0),n);
      p=1-2*raw/n; k=2;
    } else {
      assert.ok(Number.isSafeInteger(r.odd_or_low_clicks)&&r.odd_or_low_clicks>=0&&r.odd_or_low_clicks<=n);
      p=r.odd_or_low_clicks/n;
    }
    close(p,r.odd_estimate);
    const lo=Math.max(0,p-k*radius(n)),hi=Math.min(1,p+k*radius(n));
    close(lo,r.odd_99[0]);close(hi,r.odd_99[1]);
    observed[kind]=[lo,hi];
  }
  stats[label]=observed;
}
for(const [source,expected] of Object.entries(all.scores)) {
  const arms=Object.entries(stats).filter(([label])=>label.startsWith(source+'_')).map(([,s])=>Object.values(s));
  const models={independent_charge_conditioned_colours:1/3,fully_antisymmetric_pair:1,fully_symmetric_pair:0,aligned_different_sharp_colours:0.5};
  const counts=Object.fromEntries(Object.entries(models).map(([name,p])=>[name,arms.filter(a=>a.every(([lo,hi])=>lo<=p&&p<=hi)).length]));
  const levels=[...new Set(Object.values(counts))].sort((a,b)=>b-a);
  const ranks=Object.fromEntries(Object.entries(counts).map(([name,n])=>[name,levels.indexOf(n)+1]));
  assert.deepEqual(counts,expected.count_requiring_all_three_readers);
  assert.deepEqual(ranks,expected.dense_rank);
  assert.equal(arms.filter(a=>a.some(([lo])=>lo>0.5)).length,expected.stages_crossing_separable_ceiling);
}
console.log('Audited',panel.admissions.length,'bookings,',eligible.length,'eligible pairs,',basisTests,'native WASM quiet terms and',labels.length*3,'observer-count records.');
