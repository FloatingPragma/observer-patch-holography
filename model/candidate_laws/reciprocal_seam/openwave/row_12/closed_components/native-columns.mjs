// Project every Collider column onto the additive stock counts the two owners compare.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options:{ldc:{type:'string'},write:{type:'boolean'}}});
const local = path => new URL(path, import.meta.url);
const root = resolve(values.ldc ?? fileURLToPath(local('../../../../../../../large-defect-collider/')));
const hash = value => createHash('sha256').update(value).digest('hex');
const binary = readFileSync(resolve(root,'docs/LSS/engine/lss.wasm'));
const reader = resolve(root,'docs/LSS/electric-field.js');
assert.equal(hash(binary),'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(hash(readFileSync(reader)),'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {materialTerms} = await import(pathToFileURL(reader));
const colour = stock => stock >= 1 && stock <= 3 ? stock : 0;
const signatures = new Set();
const written = [];
for (const operation of ['repair','exchange','withhold']) {
  let outputs=0, quiet=0;
  for (let a=0;a<7;a++) for (let b=0;b<7;b++) {
    const terms=materialTerms(kernel,operation,a,b);
    outputs+=terms.length;
    for (const term of terms) {
      const counts=Array(7).fill(0);
      counts[a]--; counts[b]--; counts[term.left]++; counts[term.right]++;
      if (counts.some(x=>x!==0)) signatures.add(counts.join(','));
      if (operation==='repair') {
        assert.deepEqual([colour(term.left),colour(term.right)],[colour(a),colour(b)]);
        if(a<6 && b<6) {
          assert.deepEqual([terms.length,term.left,term.right,term.collar,term.amplitudeHalves,term.changeThirds],
                           [1,a,b,null,2,0]);
          quiet++;
        }
      }
      if (operation==='exchange')
        assert.deepEqual([terms.length,term.left,term.right,term.collar,term.amplitudeHalves],[1,b,a,null,2]);
    }
  }
  written.push({operation,ordered_inputs:49,outputs,quiet_vacancy_single_repair_columns:quiet});
}
assert.deepEqual([...signatures],['-1,0,0,0,1,1,-1']);
const record={wasm_sha256:hash(binary),reader_sha256:hash(readFileSync(reader)),operations:written,
  nonzero_net_stock_counts:[...signatures].map(row=>row.split(',').map(Number)),
  basis:['vacant','colour 1','colour 2','colour 3','upper weak','lower weak','double']};
const out=local('native-columns.json');
if(values.write) writeFileSync(out,JSON.stringify(record,null,2)+'\n');
else assert.deepEqual(record,JSON.parse(readFileSync(out)));
console.log(JSON.stringify(record.operations));
