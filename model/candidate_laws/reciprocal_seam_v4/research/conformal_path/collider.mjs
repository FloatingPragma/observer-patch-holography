// Read the single-stock columns from the Collider, including the two equal labels.
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';

const root = resolve(process.argv[2], 'docs/LSS/engine');
const bytes = readFileSync(resolve(root, 'lss.wasm'));
const sha256 = createHash('sha256').update(bytes).digest('hex');
assert.equal(sha256, JSON.parse(readFileSync(resolve(root, 'module.json'))).sha256);
const {instance: {exports: k}} = await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(), 1);
const columns = [];
for (const a of [1, 2]) for (const b of [1, 2]) {
    assert.equal(k.electric_charge_thirds(a), 1);
    assert.equal(k.electric_term_count(1, a, b), 1);
    const c = Array.from({length: 6}, (_, i) => k.electric_term_value(1, a, b, 0, i));
    assert.deepEqual(c, [b, a, 2, -1, 0, 0]);
    columns.push({input: [a, b], output: c});
}
console.log(JSON.stringify({sha256, columns}, null, 2));
