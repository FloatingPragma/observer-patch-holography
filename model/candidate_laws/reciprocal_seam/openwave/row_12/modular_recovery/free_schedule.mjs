// Release one native face step after each booked swap on the complete smallest archived sphere.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {join,resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';
const {values}=parseArgs({options:{archive:{type:'string'},ldc:{type:'string'},write:{type:'boolean'}}});
assert.ok(values.archive,'Supply the level1 directory');
const local=p=>new URL(p,import.meta.url);
const sha=b=>createHash('sha256').update(b).digest('hex');
const manifestRaw=readFileSync(join(values.archive,'manifest.json'));
const manifest=JSON.parse(manifestRaw);
const input=JSON.parse(readFileSync(local('../complete_code_circuit/observations.json')));
assert.equal(sha(manifestRaw),input.level1_manifest_sha256);
assert.equal(manifest.owners,80);
function data(name) {
  const bytes=readFileSync(join(values.archive,'material',name));
  assert.equal(sha(bytes),manifest.files['level1/material/'+name].sha256);
  return bytes;
}
const rows=data('rows.u8'), nb=data('neighbors.u32'), back=data('reverse.u8');
const peers=Array.from(back,(_,i)=>nb.readUInt32LE(4*i));
const enrolled=Array.from(back,(t,i)=>Number(Boolean(
  (rows[48*Math.floor(i/3)+7]&(1<<(i%3))) && (rows[48*peers[i]+7]&(1<<t)))));
const root=resolve(values.ldc??fileURLToPath(local('../../../../../../../large-defect-collider')));
const engine=join(root,'docs/LSS');
const reader=join(engine,'electric-field.js'), full=join(engine,'sphere-field.js');
const raw=readFileSync(join(engine,'engine/lss.wasm'));
const pins=JSON.parse(readFileSync(local('../closed_components/native-columns.json')));
assert.equal(sha(raw),pins.wasm_sha256);
assert.equal(sha(readFileSync(reader)),pins.reader_sha256);
const kernel=(await WebAssembly.instantiate(raw)).instance.exports;
const {materialTerms,rational,showFraction}=await import(pathToFileURL(reader));
const {chartFromWiring,faceCycle,SphereField}=await import(pathToFileURL(full));
const chart=chartFromWiring({owners:80,peers,back,enrolled});
assert.equal(chart.owners.length,80);
const f=Array.from(chart.corners).findIndex((c,i)=>c===6 && chart.nativesIn[i]===1);
const ring=faceCycle(chart,f);
assert.equal(new Set(ring).size,6);
const [a,b]=ring;
const edge=(u,v)=>{
  const slot=[0,1,2].find(s=>peers[3*u+s]===v);
  const i=chart.seamOfDart[3*u+slot];
  assert.ok(Number.isInteger(i) && i>=0);
  return i;
};
const idx=ring.map((u,i)=>edge(u,ring[(i+1)%6]));
const sub=(x,y)=>rational(x.n*y.d-y.n*x.d,x.d*y.d);
const mul=(x,y)=>rational(x.n*y.n,x.d*y.d);
const neg=x=>rational(-x.n,x.d);
const minimum=(previous,value)=>{
  const magnitude=value.n<0n?neg(value):value;
  return !previous || magnitude.n*previous.d<previous.n*magnitude.d ? magnitude : previous;
};
function run(word,direction,interleave) {
  const stock=[...word,0], replay=new SphereField(chart), events=[];
  let hole=5;
  for(let k=0;k<30;k++) {
    const before=(hole-direction+6)%6, left=direction===1?before:hole, right=(left+1)%6;
    const terms=materialTerms(kernel,'exchange',stock[left],stock[right]);
    assert.equal(terms.length,1);
    const t=terms[0];
    const delta=rational((ring[left]<ring[right]?1:-1)*t.changeThirds);
    replay.kickSeam(idx[left],delta);
    events.push([idx[left],delta]);
    [stock[left],stock[right]]=[t.left,t.right];
    hole=before;
    if(interleave) replay.step();
  }
  assert.deepEqual(stock,[...word,0]);
  assert.ok(replay.gauss().every(q=>q.n===0n));
  const output={face:replay.face(f),seam:replay.read(a,b),
                nonzero_seams:replay.E.filter(x=>x!==0n).length,
                nonzero_faces:replay.b.filter(x=>x!==0n).length};
  for(const [i,delta] of events.reverse()) {
    if(interleave) replay.step(rational(1,3),true);
    replay.kickSeam(i,neg(delta));
  }
  assert.ok(replay.equals(new SphereField(chart)));
  return output;
}
const registered=[1,2,3,4,5];
const staged=run(registered,1,false);
assert.equal(staged.nonzero_seams+staged.nonzero_faces,0);
const controls={};
for(const [name,word] of [['all_upper',[4,4,4,4,4]],['canonical_complete',registered],
                         ['weak_only_controls',[4,4,4,4,5]]]) {
  const x=run(word,1,true);
  controls[name]={magnetic:showFraction(x.face),electric:showFraction(x.seam),
                  nonzero_seams:x.nonzero_seams,nonzero_faces:x.nonzero_faces};
}
assert.deepEqual([controls.all_upper.nonzero_seams,controls.all_upper.nonzero_faces],[0,0]);
let summaries=[];
for(const direction of [1,-1]) {
  let visible=0,cross=0,checked=0,minFace=null,minDet=null;
  for(let u=0;u<5;u++)for(let l=0;l<5;l++){
    if(u===l) continue;
    const word=Array(5);
    let c=1;
    for(let i=0;i<5;i++) word[i]=i===u?4:i===l?5:c++;
    const weak=word.map(x=>x<=3?4:x); // keep the same lower weak and replace only coloured stocks with upper.
    const applied=run(word,direction,true), base=run(weak,direction,true);
    // Two readings have no common zero for any colour coefficient if det[b,applied-b] is nonzero.
    const det=sub(mul(base.face,sub(applied.seam,base.seam)),mul(base.seam,sub(applied.face,base.face)));
    minFace=minimum(minFace,applied.face);
    minDet=minimum(minDet,det);
    visible+=Number(applied.face.n!==0n);
    cross+=Number(det.n!==0n);
    checked++;
  }
  summaries.push({direction,distinct_weak_placements:checked,
    nonzero_selected_face:visible,minimum_absolute_face:showFraction(minFace),
    no_common_zero_of_face_and_seam:cross,minimum_absolute_determinant:showFraction(minDet),
    material_permutations_accounted_for:6*checked});
}
for(const reversed of [false,true]) {
  const counts=[];
  for(let letter=1;letter<=5;letter++) {
    const pair=reversed?[0,letter]:[letter,0];
    const terms=materialTerms(kernel,'exchange',...pair);
    assert.equal(terms.length,1);
    const t=terms[0];
    assert.deepEqual([t.left,t.right,t.amplitudeHalves,t.collar],[pair[1],pair[0],2,null]);
    if(letter<=3) counts.push(t.changeThirds);
  }
  assert.equal(new Set(counts).size,1);
}
const out={manifest_sha256:sha(manifestRaw),released_field_reader_sha256:sha(readFileSync(full)),
  material_reader_sha256:sha(readFileSync(reader)),wasm_sha256:sha(raw),observer:0,sphere_owners:80,
  component_owners:chart.owners.length,enrolled_seams:chart.left.length,chart_faces:chart.faces,
  selected_first_elementary_hexagon:f,ring,selected_seam:[a,b],booked_and_field_appointments:30,
  fixed_source_order:registered,staged_complete_residual_zero:true,controls,enumeration:summaries};
const filename=local('free-schedule.json');
if(values.write)writeFileSync(filename,JSON.stringify(out,null,2)+'\n');
else assert.deepEqual(out,JSON.parse(readFileSync(filename)));
console.log(JSON.stringify(summaries));
