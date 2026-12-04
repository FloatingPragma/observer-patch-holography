// Two commissioned full exchanges on an enrolled cut, followed by their inverses.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { ElectricField, showFraction } from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const dir = new URL('../../../../../../../large-defect-collider/docs/LSS/', import.meta.url);
const wasm = readFileSync(new URL('engine/lss.wasm', dir));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const seams = [[1597173357n, 1597173359n], [1597173370n, 1597173373n]];
const pilot = 4;
const columns = [];
for (const [inside, outside] of seams) {
  const reads = [];
  for (let label = 0; label < 7; label++) {
    const field = new ElectricField([[inside, outside]], []);
    const stocks = new Map([[inside, label], [outside, pilot]]);
    const out = field.compare(kernel, 'exchange', stocks, inside, outside, 0);
    const incoming = stocks.get(outside);
    const receipt = Number(showFraction(out.peer));
    const reverted = field.compare(kernel, 'exchange', stocks, inside, outside, 0);
    assert.equal(showFraction(reverted.peer), '0');
    assert.equal(stocks.get(inside), label);
    assert.equal(stocks.get(outside), pilot);
    reads.push([incoming, receipt]);
  }
  columns.push(reads);
}
process.stdout.write(JSON.stringify({columns, sha256: createHash('sha256').update(wasm).digest('hex')}));
