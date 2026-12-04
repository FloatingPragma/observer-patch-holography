// Read the supplied preparations through the shipped Collider and its native material kernel.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {ElectricField, materialTerms, rational, showFraction} from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const job = JSON.parse(readFileSync(0,'utf8'));
const bytes = readFileSync(new URL('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm',import.meta.url));
const wasmSha = createHash('sha256').update(bytes).digest('hex');
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const real = s => rational(...String(s).split('/').map(BigInt));
const initial = values => values.map(([a,b,v])=>[a,b,real(v)]);
const stocks = values => new Map(Object.entries(values).map(([a,b])=>[BigInt(a),b]));
const traces = {};
for(const [label,arm] of Object.entries(job.arms)) {
  traces[label]={};
  for(const [type,count] of [['full',3],['reflector_parked',2],['two_marks',3],['no_tag',3]]) {
    const field=new ElectricField(job.edges,job.faces.slice(0,count),initial(arm.initial));
    const material=stocks(arm.stocks);
    const tour=job.tour;
    if (type !== 'no_tag') {
      for(let i=0;i<tour.length;i++) field.compare(kernel,'exchange',material,tour[i],tour[(i+1)%tour.length],0);
    }
    assert.deepEqual(material,stocks(arm.stocks));
    const records=[];
    for(let i=0;i<=job.steps;i++) {
      if (type==='two_marks' && i===job.second_launch) {
        const reversed=[tour[0],...tour.slice(1).reverse()];
        for(let j=0;j<reversed.length;j++) field.compare(kernel,'exchange',material,reversed[j],reversed[(j+1)%reversed.length],0);
        assert.deepEqual(material,stocks(arm.stocks));
      }
      records.push([...job.heads.map(([a,b])=>field.read(a,b)),
        ...job.faces.map(face=>field.faces.get(face.join(','))?.magnetic ?? rational(0))].map(showFraction));
      if(i<job.steps) field.step(real('1/3'));
    }
    traces[label][type]=records;
  }
}
const pairWork=[];
for(const pair of job.pairs) {
  const field=new ElectricField(pair.edges,[],initial(pair.flux));
  const material=stocks(pair.stocks);
  for(const [a,b] of pair.edges) field.compare(kernel,'repair',material,a,b,0);
  assert.deepEqual(material,stocks(pair.stocks));
  let squared=0n;
  for(const [a,b,s] of pair.flux) {
    const measured=field.read(a,b);
    assert.equal(showFraction(measured),s);
    assert.equal(measured.d,1n);
    squared+=measured.n**2n;
  }
  pairWork.push(showFraction(rational(squared,2n)));
}
const arm=job.arms.loaded;
const field=new ElectricField(job.edges,job.faces,initial(arm.initial));
const material=stocks(arm.stocks);
const seam=[job.hub,job.leaves[0]];
const swapFlux=[showFraction(field.read(...seam))];
for(let i=0;i<2;i++){
  field.compare(kernel,'exchange',material,...seam,0);
  swapFlux.push(showFraction(field.read(...seam)));
}
assert.deepEqual(material,stocks(arm.stocks));
const storage=job.stored_loop;
const storedWork={};
let storedRelease;
for(const [name,indices] of Object.entries({blank:[],source:[0],near:[1],far:[2],near_pair:[0,1],far_pair:[0,2]})) {
  const f=new ElectricField(storage.edges,[storage.stored_face],initial(storage.initial));
  const charges=stocks(storage.stocks);
  for(const i of indices){
    const path=storage.operations[i];
    for(let j=1;j<path.length;j++) f.compare(kernel,'exchange',charges,path[j-1],path[j],0);
  }
  assert.deepEqual(charges,stocks(storage.stocks));
  let n=0n;
  for(const [a,b,prior] of storage.initial){
    const after=f.read(a,b);
    assert.equal(after.d,1n);
    n+=after.n**2n-BigInt(prior)**2n;
  }
  storedWork[name]=showFraction(rational(n,2n));
  if(name==='source'){
    f.step(real('1/3'));
    storedRelease=showFraction(f.faces.get(storage.stored_face.join(',')).magnetic);
  }
}
// The native branch menu reads the two stocks. Exercise every branch at
// signed, zero and fractional initial flux and compare the actual receipts.
let menuCount = 0;
let branchCount = 0;
let materialReceipts = 0;
const testedFluxes = ['0', '-3', '3', '1/3'];
for (const operation of ['repair', 'exchange', 'withhold']) {
  for (let left = 0; left < 7; left++) {
    for (let right = 0; right < 7; right++) {
      const terms = materialTerms(kernel, operation, left, right);
      menuCount++;
      for (const [branch, term] of terms.entries()) {
        branchCount++;
        for (const flux of testedFluxes) {
          const pair = [1n, 2n];
          const before = real(flux);
          const field = new ElectricField([pair], [], [[...pair, before]]);
          const material = new Map([[1n, left], [2n, right]]);
          const receipt = field.compare(kernel, operation, material, ...pair, branch);
          assert.deepEqual(receipt.term, term);
          assert.deepEqual([...material.values()], [term.left, term.right]);
          assert.deepEqual(receipt.outward, rational(before.n + BigInt(term.changeThirds) * before.d, before.d));
          materialReceipts++;
        }
      }
    }
  }
}
const materialAudit = {stock_operation_menus:menuCount, branches:branchCount,
  receipts:materialReceipts, prior_fields:testedFluxes};
process.stdout.write(JSON.stringify({material_audit:materialAudit,wasm_sha256:wasmSha,traces,pair_work:pairWork,swap_flux:swapFlux,stored_work:storedWork,stored_release:storedRelease}));
