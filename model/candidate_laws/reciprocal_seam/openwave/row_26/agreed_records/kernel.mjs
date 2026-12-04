// Read both ends of every sharp native repair branch, retaining its probability.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import {
  ElectricField, materialTerms, showFraction
} from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const collider = new URL('../../../../../../../large-defect-collider/docs/LSS/', import.meta.url);
const binary = readFileSync(new URL('engine/lss.wasm', collider));
const reader = readFileSync(new URL('electric-field.js', collider), 'utf8').replaceAll('\r\n', '\n');
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const guard = 1597173357n;
const exterior = 1597173359n;
const columns = {};

for (let left = 0; left < 7; left++) {
  for (let right = 0; right < 7; right++) {
    const branches = materialTerms(kernel, 'repair', left, right);
    columns[[left, right]] = branches.map((term, branch) => {
      const field = new ElectricField([[guard, exterior]], []);
      const stocks = new Map([[guard, left], [exterior, right]]);
      const receipt = field.compare(kernel, 'repair', stocks, guard, exterior, branch);
      assert.equal(showFraction(receipt.outward), String(term.changeThirds));
      assert.equal(showFraction(receipt.peer), String(-term.changeThirds));
      return [receipt.term.left, receipt.term.right, receipt.term.changeThirds,
              receipt.term.amplitudeHalves ** 2];
    });
  }
}

process.stdout.write(JSON.stringify({
  digest: createHash('sha256').update(binary).digest('hex'),
  readerDigest: createHash('sha256').update(reader).digest('hex'),
  columns
}));
