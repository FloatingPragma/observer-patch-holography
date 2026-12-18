// Run the installed v5 Collider gate in memory, retaining the nine links.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';

function source(file, hash) {
  const x = readFileSync(join(process.argv[2], 'docs/LSS', file), 'utf8').replaceAll('\r\n', '\n');
  assert.equal(createHash('sha256').update(x).digest('hex'), hash);
  return x;
}
const url = x => 'data:text/javascript;base64,' + Buffer.from(x).toString('base64');
const kernel = source('v5-kernel.js',
  '721d01a37db42cea1152741f27a328f88c7f370b8e8f1b8473de0b1f08045018');
const release = source('v5-release.js',
  'ea17eda7da716e9a383d2326124a7a6cedfd5a34d06b367a7205f5b6bd11bc68');
const {input, free} = await import(url(
  release.replace("'./v5-kernel.js'", JSON.stringify(url(kernel))) + '\nexport {input,free};\n'));

const {fields, end} = JSON.parse(readFileSync(0, 'utf8'));
const pulse = v => free(v, [8, 9], 8);
const weight = ({z:[x, y]}) => x*x + y*y;
function hit(v) {
  assert.ok(Math.abs(v.map(weight).reduce((a,b) => a+b, 0) - 1) < 1e-10);
  return v.filter(t => t.word[9] === 1).map(weight).reduce((a,b) => a+b, 0);
}
// DBACXZUTHY. Record the charge on a separate control before the hold.
const launch = input([4,0,0,0,0,0,0,0,1,4], fields);
const initial = pulse([launch]);
function returns(v) {
  const values = [];
  for (let n = 0; n <= end; ++n) {
    values.push(hit(pulse(v)));
    if (n < end) v = free(v, [0,1], 0);
  }
  return values;
}
const marked = initial.map(t => ({...t, tape:[t.word[8]]}));
console.log(JSON.stringify({single:hit(initial), clean:returns(initial), marked:returns(marked)}));
