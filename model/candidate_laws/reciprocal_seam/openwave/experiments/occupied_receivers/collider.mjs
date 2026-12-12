// From the RER checkout use the sibling Collider or give its root as argument.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const root = process.argv[2] ?? fileURLToPath(new URL('../../../../../../../large-defect-collider', import.meta.url));
const file = name => resolve(root, 'docs/LSS', name);
const wasm = readFileSync(file('engine/lss.wasm'));
const digest = x => createHash('sha256').update(x).digest('hex');
assert.equal(digest(wasm), '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(digest(readFileSync(file('electric-field.js'))), '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const { materialTerms } = await import(pathToFileURL(file('electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const unique = xs => [...new Set(xs)].sort((a,b) => a-b);

// Hold the matter and collar columns fixed in the comparison laws. Double
// the raw scale for exact halves. The receiving double is the left endpoint.
function test(label, replacement, weakGate, preparedGate) {
  function terms(operation, a, b) {
    const columns = materialTerms(kernel, operation, a, b);
    let norm = 0;
    for (const c of columns) {
      norm += c.amplitudeHalves ** 2;
      if (replacement) {
        const q = replacement;
        assert.equal(q[a]+q[b], q[c.left]+q[c.right]);
        c.pulse = q[c.left]-q[a];
      } else {
        c.pulse = 2*c.changeThirds;
      }
    }
    assert.equal(norm, 4);
    return columns;
  }
  function delivery(s) {
    const [out] = terms('exchange', 6, s);
    const [back] = terms('exchange', out.left, out.right);
    assert.deepEqual([out.left,out.right,back.left,back.right,out.pulse+back.pulse], [s,6,6,s,0]);
    return out.pulse;
  }
  const formed = [], born = [];
  for (const [a,b] of [[0,6],[6,0]]) {
    const branches = terms('repair', a, b);
    assert.equal(branches.length, 4);
    for (const c of branches) {
      const left = delivery(c.left), right = delivery(c.right);
      formed.push(left,right);
      born.push(a === 0 ? c.pulse : -c.pulse);
      assert.equal(c.pulse, a === 0 ? 0-right : left);
    }
  }
  const prepared = unique([1,2,3,4,5].map(delivery));
  const weak = unique(formed);
  assert.deepEqual(weak, weakGate);
  assert.deepEqual(prepared, preparedGate);
  assert.deepEqual(unique(born), unique(weak.map(p => 0-p)));
  console.log(label, JSON.stringify({occupied:weak, prepared, birth:unique(born)}));
}
test('Collider', null, [0,6], [0,6,8]);
test('whole colour', [0,6,6,6,0,-6,-6], [0,6], [0,6,12]);
test('plus half per load', [0,5,5,5,3,-3,0], [-3,3], [-3,3,5]);
test('two same-sign halves', [0,2,2,2,-3,-3,-6], [3], [3,8]);
test('twice the gain', [0,4,4,4,0,-12,-12], [0,12], [0,12,16]);
