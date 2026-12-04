// Carry five stocks along disjoint enrolled paths and independently test ordinary repair.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { ElectricField, materialTerms, showFraction } from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const request = JSON.parse(readFileSync(0, 'utf8'));
const paths = request.paths.map(path => path.map(BigInt));
assert.equal(new Set(paths.flat()).size, paths.length * 4);
const bytes = readFileSync(new URL('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm', import.meta.url));
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
function checkPath(path, label) {
  const bonds = path.slice(1).map((to, i) => [path[i], to]);
  const field = new ElectricField(bonds, []);
  const stocks = new Map(path.map((owner,i)=>[owner,i ? 4 : label]));
  const exchanged = [];
  for (const [from,to] of bonds) {
    const receipt = field.compare(kernel,'exchange',stocks,from,to,0);
    exchanged.push([stocks.get(to), Number(showFraction(receipt.peer))]);
  }
  for (const [from,to] of [...bonds].reverse()) {
    const undo = field.compare(kernel,'exchange',stocks,from,to,0);
    assert.equal(showFraction(undo.peer),'0');
  }
  assert.deepEqual(path.map(o=>stocks.get(o)),[label,4,4,4]);
  const passive = {};
  for (const pilot of [0,4]) {
    // Only the first link can branch on these preparations. On subsequent
    // links measure every native term and require a deterministic outcome.
    const branches = materialTerms(kernel,'repair',label,pilot);
    passive[pilot] = branches.map((branch,i)=>{
      const active = new ElectricField(bonds,[]);
      const readings = new Map(path.map((o,j)=>[o,j ? pilot : label]));
      const result = [];
      for (const [index,[from,to]] of bonds.entries()) {
        if (index) assert.equal(materialTerms(kernel,'repair',readings.get(from),readings.get(to)).length,1);
        const receipt=active.compare(kernel,'repair',readings,from,to,index ? 0 : i);
        result.push([readings.get(to),Number(showFraction(receipt.peer))]);
      }
      return {quarterWeight:branch.amplitudeHalves**2, readings:result};
    });
  }
  return {exchanged,passive};
}
process.stdout.write(JSON.stringify({
  digest:createHash('sha256').update(bytes).digest('hex'),
  columns:paths.map(path=>Array.from({length:7},(_,label)=>checkPath(path,label)))
}));
