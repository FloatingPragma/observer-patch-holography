// Execute each sharp path on its own preparation. All oriented links start at zero.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const digest = bytes => createHash('sha256').update(bytes).digest('hex');
const engine = readFileSync(resolve(process.argv[2], 'docs/LSS/engine/lss.wasm'));
const reader = resolve(process.argv[2], 'docs/LSS/electric-field.js');
const wasm = digest(engine), js = digest(readFileSync(reader));
assert.equal(wasm, '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(js, '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const kernel = (await WebAssembly.instantiate(engine)).instance.exports;
const {ElectricField} = await import(pathToFileURL(reader));
let calls = 0;

function walk({ring, start, steps, mask, turn}) {
  assert.ok(ring.length >= 4 && ring.length === start.length);
  assert.ok(start.every(s => Number.isInteger(s) && s >= 0 && s < 7));
  assert.ok([mask, turn].every(m => Number.isInteger(m) && m >= 0 && m <= 3));
  const stocks = new Map(ring.map((owner, i) => [BigInt(owner), start[i]]));
  assert.equal(stocks.size, ring.length);
  const edges = ring.map((a, i) => [a, ring[(i + 1) % ring.length]]);
  const links = new ElectricField(edges);
  function swap(i) {
    assert.ok(Number.isInteger(i) && i >= 0 && i < edges.length);
    const {term, before, outward, peer} = links.compare(kernel, 'exchange', stocks, ...edges[i], 0);
    calls++;
    assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.collar, term.coin],
                     [before[1], before[0], 2, null, null]);
    assert.equal(outward.n, -peer.n);
    assert.equal(outward.d, peer.d);
    assert.equal(outward.d, 1n);
  }
  if (mask & 1) swap(0);
  if (mask & 2) swap(2);
  for (const i of steps) swap(i);
  if (turn & 2) swap(2);
  if (turn & 1) swap(0);
  const flux = edges.map(([a,b]) => Number(links.read(a,b).n));
  return {end: [...stocks.values()], flux};
}

const cases = JSON.parse(readFileSync(0, 'utf8')).cases.map(walk);
console.log(JSON.stringify({wasm, js, calls, cases}));
