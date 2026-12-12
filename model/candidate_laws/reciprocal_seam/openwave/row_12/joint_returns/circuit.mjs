// The address schedule is independent of the two unknown single letters.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const digest = path => createHash('sha256').update(readFileSync(path)).digest('hex');
const engine = resolve(process.argv[2], 'docs/LSS/engine/lss.wasm');
const reader = resolve(process.argv[2], 'docs/LSS/electric-field.js');
const wasm = digest(engine), js = digest(reader);
assert.equal(wasm, '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(js, '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const kernel = (await WebAssembly.instantiate(readFileSync(engine))).instance.exports;
const {ElectricField} = await import(pathToFileURL(reader));
const {rings, routes} = JSON.parse(readFileSync(0, 'utf8'));
const runs = [], weak = [];
let calls = 0;
for (const ring of rings) {
  const edges = ring.map((a,i) => [a,ring[(i+1)%ring.length]]);
  // Absolute calibration on a separate sharp preparation. No colour enters.
  const [x,y] = edges[0];
  weak.push([4,5].map(w => {
    const stocks = new Map([[BigInt(x),0],[BigInt(y),w]]);
    const link = new ElectricField([[x,y]],[]);
    const pulse = link.compare(kernel,'exchange',stocks,x,y,0);
    assert.deepEqual([...stocks.values()],[w,0]);
    assert.equal(pulse.outward.n,-pulse.peer.n);
    assert.equal(pulse.outward.d,1n);
    return Number(pulse.outward.n);
  }));
  for (const steps of routes[ring.length]) {
    const words = [];
    for (let a=1; a<=5; a++) for (let b=1; b<=5; b++) {
      const stock = new Map(ring.map((key,i) => [BigInt(key), [a,b][i] ?? 0]));
      const before = [...stock.values()];
      const links = new ElectricField(edges, []);
      for (const i of steps) {
        const result = links.compare(kernel,'exchange',stock,...edges[i],0);
        calls++;
        const {left,right,amplitudeHalves,collar,coin} = result.term;
        assert.deepEqual([left,right,amplitudeHalves,collar,coin],
                         [result.before[1],result.before[0],2,null,null]);
        assert.equal(result.outward.n,-result.peer.n);
        assert.equal(result.outward.d,result.peer.d);
      }
      assert.deepEqual([...stock.values()],before);
      const word = edges.map(([x,y]) => {
        const h = links.read(x,y);
        assert.equal(h.d,1n);
        return Number(h.n);
      });
      assert.ok(word.every(h => h === word[0]));
      words.push(word[0]);
    }
    runs.push(words);
  }
}
console.log(JSON.stringify({wasm,js,circuit_calls:calls,weak_calls:2*rings.length,weak,runs}));
