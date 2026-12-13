// Repeat every signed exchange and face step with the pinned Collider kernel.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const path = name => resolve(process.argv[2], 'docs/LSS', name);
const digest = data => createHash('sha256').update(data).digest('hex');
const wasm = readFileSync(path('engine/lss.wasm'));
const code = path('electric-field.js');
assert.equal(digest(wasm), '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(digest(readFileSync(code, 'utf8').replaceAll('\r\n', '\n')),
             '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, rational: R, showFraction: show} = await import(pathToFileURL(code));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {plans, faces, taps, extra} = JSON.parse(readFileSync(0, 'utf8'));

function replay({edges, initial, sites, moves, labels}, slot) {
  const values = edges.map(([x, y], i) => [x, y, R(...initial[i].split('/'))]);
  const field = new ElectricField(edges, faces, values);
  const banks = [];
  for (const [j, label] of labels.entries()) {
    // All three coherent lanes move together. No slot label is read on the apparatus.
    const count = j === 0 && label === 5 ? 3 : 1;
    banks.push(Array.from({length: count}, (_, i) =>
      new Map(sites.map(x => [BigInt(x), x === 1553752688 && i === slot % count ? label : 0]))));
  }
  const get = () => taps.map(([a, b]) => {
    const v = field.read(a, b);
    assert.deepEqual(field.read(b, a), R(-v.n, v.d));
    return show(v);
  });
  const result = [];
  for (let k = 0; k < moves.length + extra; k++) {
    for (const [lane, a, b] of moves[k % moves.length]) {
      for (const bank of banks[lane]) {
        assert.equal(bank.get(BigInt(b)), 0);
        const {term, peer, outward} = field.compare(kernel, 'exchange', bank, a, b, 0);
        assert.equal(term.amplitudeHalves, 2);
        assert.deepEqual(peer, R(-outward.n, outward.d));
      }
    }
    const before = get();
    field.step();
    result.push([before, get()]);
  }
  return result;
}

const output = {};
for (const [key, plan] of Object.entries(plans)) {
  output[key] = replay(plan, 0);
  for (const i of [1, 2]) assert.deepEqual(replay(plan, i), output[key]);
}
console.log(JSON.stringify(output));
