// Read each requested seam on a matched preparation and reverse the exchange.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { ElectricField, showFraction } from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const dir = new URL('../../../../../../../large-defect-collider/docs/LSS/', import.meta.url);
const wasm = readFileSync(new URL('engine/lss.wasm', dir));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const joint = process.argv[2] === '--joint' ? JSON.parse(readFileSync(0, 'utf8')) : null;
const requested = joint?.seams ?? (process.argv[2] ? JSON.parse(process.argv[2]) : null);
const seams = requested
  ? requested.map(([inside, outside]) => [BigInt(inside), BigInt(outside)])
  : [[1597173357n, 1597173359n], [1597173370n, 1597173373n]];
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
const result = { columns, sha256: createHash('sha256').update(wasm).digest('hex') };
if (joint) {
  assert.equal(new Set(seams.flat()).size, 2 * seams.length);
  const forward = seams.map((_, i) => i);
  for (const labels of joint.labels) {
    assert.equal(labels.length, seams.length);
    for (const order of [forward, [...forward].reverse()]) {
      const field = new ElectricField(seams, []);
      const stocks = new Map();
      seams.forEach(([inside, outside], i) => {
        stocks.set(inside, labels[i]);
        stocks.set(outside, pilot);
      });
      for (const i of order) {
        const [inside, outside] = seams[i];
        const receipt = field.compare(kernel, 'exchange', stocks, inside, outside, 0);
        assert.deepEqual([stocks.get(outside), Number(showFraction(receipt.peer))], columns[i][labels[i]]);
      }
      for (const i of [...order].reverse()) {
        const [inside, outside] = seams[i];
        const undo = field.compare(kernel, 'exchange', stocks, inside, outside, 0);
        assert.equal(showFraction(undo.peer), '0');
        assert.equal(stocks.get(inside), labels[i]);
        assert.equal(stocks.get(outside), pilot);
      }
    }
  }
  result.jointRecordsCheckedInBothOrders = joint.labels.length;
}
process.stdout.write(JSON.stringify(result));
