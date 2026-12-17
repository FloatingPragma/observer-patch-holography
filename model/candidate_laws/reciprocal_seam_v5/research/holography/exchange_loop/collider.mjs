// Read the unmodified Collider source, exposing its local gate in memory.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';

const digest = s => createHash('sha256').update(s).digest('hex');
const folder = join(process.argv[2], 'docs/LSS');
function read(file, hash) {
  const text = readFileSync(join(folder, file), 'utf8').replaceAll('\r\n', '\n');
  assert.equal(digest(text), hash, file);
  return text;
}
const url = text => 'data:text/javascript;base64,' + Buffer.from(text).toString('base64');
const kernel = url(read('v5-kernel.js',
  '721d01a37db42cea1152741f27a328f88c7f370b8e8f1b8473de0b1f08045018'));
const driver = read('v5-release.js',
  'ea17eda7da716e9a383d2326124a7a6cedfd5a34d06b367a7205f5b6bd11bc68');
export const {initialLabel, simulate, charges, loads} = await import(kernel);
export const {input, free, add} = await import(url(
  driver.replace("'./v5-kernel.js'", JSON.stringify(kernel)) + '\nexport {input, free, add};\n'));
