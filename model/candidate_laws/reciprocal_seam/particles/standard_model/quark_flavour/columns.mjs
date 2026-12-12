// Read the complete native alphabet. The Python route calculation uses these columns.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const local = name => new URL(name, import.meta.url);
const root = process.argv[2] ?? fileURLToPath(local('../../../../../../../large-defect-collider/'));
const pins = JSON.parse(readFileSync(local('../../../openwave/row_12/closed_components/native-columns.json')));
const bytes = readFileSync(resolve(root, 'docs/LSS/engine/lss.wasm'));
const reader = resolve(root, 'docs/LSS/electric-field.js');
const sha = data => createHash('sha256').update(data).digest('hex');
assert.equal(sha(bytes), pins.wasm_sha256);
assert.equal(sha(readFileSync(reader)), pins.reader_sha256);
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const {materialTerms} = await import(pathToFileURL(reader));
const column = operation => Array.from({length:7}, (_, a) =>
  Array.from({length:7}, (_, b) => materialTerms(kernel, operation, a, b)));
process.stdout.write(JSON.stringify({
    wasm_sha256:pins.wasm_sha256, reader_sha256:pins.reader_sha256,
    exchange:column('exchange'), repair:column('repair'), withhold:column('withhold'),
}));
