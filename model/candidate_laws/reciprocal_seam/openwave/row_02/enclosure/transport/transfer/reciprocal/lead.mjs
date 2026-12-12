// Sharp exchanges only. Singleton balance and opposite peer readings imply every cut.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2], 'docs/LSS');
function checked(file, hash) {
  const data = readFileSync(resolve(base, file));
  assert.equal(createHash('sha256').update(data).digest('hex'), hash, file);
  return data;
}
const wasm = checked('engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, rational, materialTerms} =
  await import(pathToFileURL(resolve(base, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {links, faces, tests} = JSON.parse(readFileSync(0, 'utf8'));
const labels = obj => new Map(Object.entries(obj).map(([x,s]) => [BigInt(x),s]));
assert.ok(links.length && tests.length);

for (const {stocks, initial, moves, finalStocks, w} of tests) {
  assert.equal(initial.length, links.length);
  assert.equal(w.length, links.length);
  const m = labels(stocks);
  const seed = links.map(([x,y],i) => [x,y,rational(...initial[i].split('/'))]);
  const f = new ElectricField(links, faces, seed);
  const cut = x => assert.deepEqual(f.enclosed([x]), rational(kernel.electric_charge_thirds(m.get(BigInt(x)))));
  function quiet() {
    for (const x of m.keys()) cut(x);
    for (const [x,y] of links) {
      const a = m.get(BigInt(x)), b = m.get(BigInt(y));
      for (const [left,right] of [[a,b],[b,a]]) {
        assert.deepEqual(materialTerms(kernel,'repair',left,right),
          [{left,right,amplitudeHalves:2,coin:null,collar:null,changeThirds:0}]);
      }
      const {n,d} = f.read(x,y);
      assert.deepEqual(f.read(y,x), rational(-n,d));
    }
  }
  quiet();
  for (const [x,y] of moves) {
    const {before,term} = f.compare(kernel,'exchange',m,x,y,0);
    assert.deepEqual([term.left,term.right,term.amplitudeHalves],[before[1],before[0],2]);
    cut(x);
    cut(y);
  }
  assert.deepEqual(m, labels(finalStocks));
  seed.forEach(([x,y,{n,d}],i) => assert.deepEqual(f.read(x,y), rational(n + BigInt(w[i])*d,d)));
  quiet();
}
console.log('Verified', tests.length, 'native transfers, calibrated cuts and quiet endpoints.');
