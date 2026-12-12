// Matched calibration on A-C. No product of the strict write is an input.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const root = resolve(process.argv[2], 'docs/LSS');
const {ElectricField} = await import(pathToFileURL(resolve(root, 'electric-field.js')));
const wasm = readFileSync(resolve(root, 'engine/lss.wasm'));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const [a, c] = process.argv.slice(3).map(Number);
const links = new ElectricField([[a,c]]);
const stock = new Map([[BigInt(a),6],[BigInt(c),0]]);
function exchange() {
  const {term, outward, peer} = links.compare(kernel, 'exchange', stock, a, c, 0);
  assert.equal(outward.n, -peer.n);
  assert.equal(term.amplitudeHalves, 2);
  return term;
}
const away = exchange(), back = exchange();
assert.deepEqual([away.left, away.right, back.left, back.right], [0,6,6,0]);
assert.equal(links.read(a,c).n, 0n);
console.log(JSON.stringify({edge:[a,c], away, back}));
