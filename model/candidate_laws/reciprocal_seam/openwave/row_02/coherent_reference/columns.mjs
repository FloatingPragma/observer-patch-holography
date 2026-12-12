// Run from RER with node <path>/columns.mjs ../large-defect-collider.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

assert.equal(process.argv.length, 3, 'Usage: node columns.mjs COLLIDER');
const base = resolve(process.argv[2], 'docs/LSS');
function checked(name, sha256) {
  const bytes = readFileSync(resolve(base, name));
  assert.equal(createHash('sha256').update(bytes).digest('hex'), sha256, name);
  return bytes;
}
const wasm = checked('engine/lss.wasm', '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js', '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {materialTerms} = await import(pathToFileURL(resolve(base, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const stocks = [0, 1, 2, 3, 4, 5, 6], q = [0, 1, 1, 1, 0, -3, -3], rows = [];
for (const op of ['repair', 'exchange']) for (const a of stocks) for (const b of stocks) {
  const terms = materialTerms(kernel, op, a, b);
  assert.equal(terms.reduce((s, t) => s + t.amplitudeHalves ** 2, 0), 4);
  for (const {left, right, changeThirds: d, coin, collar, amplitudeHalves: amp} of terms) {
    assert.equal(d, q[left] - q[a]);
    assert.equal(d, q[b] - q[right]);
    assert.equal(amp, collar === null ? 2 : left === 4 ? 1 : -1);
    if (op === 'exchange' && a === 0 && q[b] === 1) assert.equal(d, 1);
    if (a === 6) assert.ok(d >= 0);
    rows.push([op, a, b, left, right, d, coin, collar, amp]);
  }
}
assert.equal(rows.length, 55 + 49);
console.log(JSON.stringify(rows));
