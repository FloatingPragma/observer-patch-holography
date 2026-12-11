// Independently replay the two physical routes with the released Collider columns.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values}=parseArgs({options:{ldc:{type:'string'},write:{type:'boolean'}}});
const local=path=>new URL(path,import.meta.url);
const root=resolve(values.ldc??fileURLToPath(local('../../../../../../../large-defect-collider/')));
const hash=bytes=>createHash('sha256').update(bytes).digest('hex');
const binary=readFileSync(resolve(root,'docs/LSS/engine/lss.wasm'));
const reader=resolve(root,'docs/LSS/electric-field.js');
const pins=JSON.parse(readFileSync(local('../closed_components/native-columns.json')));
assert.equal(hash(binary),pins.wasm_sha256);
assert.equal(hash(readFileSync(reader)),pins.reader_sha256);
const kernel=(await WebAssembly.instantiate(binary)).instance.exports;
const {materialTerms}=await import(pathToFileURL(reader));
const rows=JSON.parse(readFileSync(local('observations.json')));
const enrollment=JSON.parse(readFileSync(local('../../row_02/charged_recoil_grating/closed-enrollment.json')));
assert.equal(enrollment.manifest_sha256,rows.manifest_sha256);
const gates=enrollment.oriented_gates_owner_peer_slots_rank_receipts_flux;
const exchange=Array.from({length:7},(_,a)=>Array.from({length:7},(_,b)=>{
  const terms=materialTerms(kernel,'exchange',a,b);
  assert.equal(terms.length,1);
  const t=terms[0];
  assert.deepEqual([t.left,t.right,t.amplitudeHalves,t.collar],[b,a,2,null]);
  return t;
}));
function* permutations(items){
  if(!items.length){yield [];return;}
  for(const x of items)for(const rest of permutations(items.filter(y=>y!==x)))yield [x,...rest];
}
function tour(initial,hole,steps){
  const stock=[...initial],f=stock.map(()=>0),n=stock.length;
  for(let k=0;k<n*(n-1);k++){
    const prev=(hole-steps+n)%n;
    const left=steps===1?prev:hole, right=(left+1)%n;
    const t=exchange[stock[left]][stock[right]];
    f[left]+=t.changeThirds;
    [stock[left],stock[right]]=[t.left,t.right];
    hole=prev;
  }
  assert.deepEqual(stock,initial);
  assert.ok(f.every(x=>x===f[0]));
  return f[0];
}
const circuits=[];
for(const ring of rows.rings){
  for(let i=0;i<ring.length;i++)
    assert.ok(gates.some(([a,b,,,rank])=>a===ring[i]&&b===ring[(i+1)%ring.length]&&rank>0));
  let checked=0;
  for(const word of permutations([1,2,3,4,5]))
    for(const direction of [-1,1])for(let hole=5;hole<10;hole++){
      assert.equal(tour([...word,0,0,0,0,0],hole,direction),0);
      checked++;
    }
  const controls=[[5],[1],[1,2,3,4,5],[1,2,3,4],[1,2,4,5],[1,2,3,3,4]];
  for(const [i,word] of controls.entries())
    assert.equal(tour([...word,...Array(10-word.length).fill(0)],9,1),rows.sharp_source_controls[i].closed_turn_raw_thirds);
  circuits.push({first_observer:ring[0],checked_word_orientation_marker_combinations:checked,directed_gates:10});
}
// A booked cyclic permutation through the actually enrolled vacant hub. The phase ramp
// is an instrument over *addresses*. Both orderings have the very same final seam record.
const stars={};
for(const n of [2,3]){
  const complete=[];
  for(const saved of rows.weak_only.arms[String(n)]){
    const initial=saved.positions.map(x=>5*x);
    const stock=[0,...initial],flux=Array(n).fill(0);
    for(const arm of [...Array.from({length:n},(_,i)=>i),0]){
      const t=exchange[stock[0]][stock[arm+1]];
      flux[arm]+=t.changeThirds;
      [stock[0],stock[arm+1]]=[t.left,t.right];
    }
    assert.deepEqual(stock,[0,initial.at(-1),...initial.slice(0,-1)]);
    const before=initial.reduce((s,x,i)=>s+i*(x===5),0);
    const after=stock.slice(1).reduce((s,x,i)=>s+i*(x===5),0);
    const residue=((after-before)%n+n)%n;
    assert.equal(residue,initial.filter(x=>x===5).length%n);
    assert.ok(flux.every(x=>x%3===0));
    assert.deepEqual(saved.local_charges_in_weak_units,initial.map(x=>x===5?-1:0));
    complete.push({word:initial,commutator_residue:residue,final_flux_thirds:flux});
  }
  stars[n]=complete;
}
const result={wasm_sha256:pins.wasm_sha256,reader_sha256:pins.reader_sha256,circuits,
  weak_only_star_observers:rows.weak_only.star,star_controls:stars};
const file=local('native.json');
if(values.write)writeFileSync(file,JSON.stringify(result,null,2)+'\n');
else assert.deepEqual(result,JSON.parse(readFileSync(file)));
console.log(JSON.stringify(circuits));
