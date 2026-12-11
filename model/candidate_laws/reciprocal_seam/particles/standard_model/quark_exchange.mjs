// Exchange two whole, identically prepared fractional fillings on the actual enrolled guides.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const local=name=>new URL(name,import.meta.url);
const {values}=parseArgs({options:{ldc:{type:'string'},write:{type:'boolean'}}});
const root=resolve(values.ldc??fileURLToPath(local('../../../../../../large-defect-collider/')));
const hash=bytes=>createHash('sha256').update(bytes).digest('hex');
const binary=readFileSync(resolve(root,'docs/LSS/engine/lss.wasm'));
const reader=resolve(root,'docs/LSS/electric-field.js');
const pins=JSON.parse(readFileSync(local('../../openwave/row_12/closed_components/native-columns.json')));
assert.equal(hash(binary),pins.wasm_sha256);
assert.equal(hash(readFileSync(reader)),pins.reader_sha256);
const kernel=(await WebAssembly.instantiate(binary)).instance.exports;
const {materialTerms}=await import(pathToFileURL(reader));
const calibrated=[0,1,1,1,0,-3,-3];
const swap=Array.from({length:7},(_,a)=>Array.from({length:7},(_,b)=>{
  const [t]=materialTerms(kernel,'exchange',a,b);
  assert.deepEqual([t.left,t.right,t.collar,t.amplitudeHalves,t.changeThirds],[b,a,null,2,calibrated[b]-calibrated[a]]);
  return t;
}));
function* permutations(items){
  if(!items.length){yield [];return;}
  for(const x of items)for(const rest of permutations(items.filter(y=>y!==x)))yield [x,...rest];
}
function parity(word){
  let sign=1;
  for(let i=0;i<word.length;i++)for(let j=0;j<i;j++)if(word[j]>word[i])sign=-sign;
  return sign;
}
function prefix(word){
  let flux=0;
  return word.slice(0,-1).map(x=>flux+=calibrated[x]);
}
function source(labels){
  const states=[];
  for(const c of permutations(labels.filter(i=>i<3)))for(const w of permutations(labels.filter(i=>i>=3)))
    states.push({word:[...c,...w].map(i=>i+1),sign:parity(c)*parity(w)});
  return states;
}
const trials=JSON.parse(readFileSync(local('quark-channels.json'))).fixtures[0].fillings;
const {enrollment,manifest_sha256}=JSON.parse(readFileSync(local('../../openwave/row_13/fragment_threshold/wide-paths.json')));
const panels={};
for(const name of ['target','reference']){
  const path=enrollment[name];
  const results=[];
  for(const filling of trials.filter(x=>[1,2].includes(x.colour_sites))){
    const states=source(filling.occupied_labels);
    const n=filling.occupied_labels.length;
    const words=new Map(states.map(s=>[s.word.join(','),s.sign]));
    let relative=0,absolute=0;
    for(const a of states)for(const b of states){
      const original=[...a.word,...b.word],stock=[...original],delta=Array(2*n-1).fill(0);
      for(let unit=0;unit<n;unit++)for(let i=unit+n-1;i>=unit;i--){
        assert.ok(enrollment.gates.some(([x,y,,,rank])=>x===path[i]&&y===path[i+1]&&rank>0));
        const t=swap[stock[i]][stock[i+1]];
        [stock[i],stock[i+1]]=[t.left,t.right];
        delta[i]+=t.changeThirds;
      }
      assert.deepEqual(stock,[...b.word,...a.word]);
      const phase=a.sign*b.sign*words.get(stock.slice(0,n).join(','))*words.get(stock.slice(n).join(','));
      if(delta.every(x=>x===0))relative+=phase;
      const initialFlux=prefix(original),finalFlux=prefix(stock);
      assert.deepEqual(initialFlux.map((v,i)=>v+delta[i]),finalFlux);
      absolute+=phase;
    }
    assert.equal(absolute,states.length**2);
    assert.equal(relative/absolute,filling.weak_sites===2?0.5:1);
    results.push({labels:filling.occupied_labels,booked_swaps:n*n,branches:states.length**2,
      real_fringe_relative_sharp_flux:relative/absolute,real_fringe_with_matching_absolute_dressing:absolute/states.length**2,
      imaginary_fringe:0});
  }
  panels[name]={source_observer:path[0],fillings:results};
}
const referencePhase=Math.cos(Math.PI);
const darkControl=panels.target.fillings.map(row=>referencePhase*row.real_fringe_with_matching_absolute_dressing);
assert.ok(darkControl.every(amplitude=>amplitude===-1));
const result={wasm_sha256:pins.wasm_sha256,reader_sha256:pins.reader_sha256,level202_manifest_sha256:manifest_sha256,
  controls:{inserted_reference_pi_with_absolute_dressing:darkControl[0]},guides:panels};
const file=local('quark-exchange.json');
if(values.write)writeFileSync(file,JSON.stringify(result,null,2)+'\n');
else assert.deepEqual(result,JSON.parse(readFileSync(file)));
console.log('Verified two whole-copy exchanges for each of 24 fractional fillings on surveyed guides.');
