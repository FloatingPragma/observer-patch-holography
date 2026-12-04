// Independently book the nine source/probe signs through the shipped material kernel.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {ElectricField, rational, showFraction} from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const job = JSON.parse(readFileSync(0, 'utf8'));
const bytes = readFileSync(new URL('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm', import.meta.url));
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const traces = {};
const delayed = {};
function measure(background, tag, launch) {
  const field = new ElectricField(job.edges, job.faces,
    job.initial.map(([a,b,x]) => [a,b,rational(...x.split('/').map(BigInt))]));
  const stocks = new Map(job.stocks.map(([a,label]) => [BigInt(a),label]));
  const original = new Map(stocks);
  function book(route, sign) {
    if (sign === 0) return;
    const path = sign > 0 ? route : route.toReversed();
    for (let i = 1; i < path.length; i++) {
      field.compare(kernel, 'exchange', stocks, path[i-1], path[i], 0);
    }
    assert.deepEqual(stocks, original);
  }
  book(job.routes[0], background);
  const records = [];
  for (let t = 0; t < job.appointments; t++) {
    if (t === launch) book(job.routes[1], tag);
    records.push(job.heads.map(([a,b]) => showFraction(field.read(a,b))));
    if (t+1 < job.appointments) field.step(rational(1,3));
  }
  return records;
}
for (const background of [-1,0,1]) {
  for (const tag of [-1,0,1]) {
    const key = [background,tag].join(',');
    traces[key] = measure(background,tag,0);
    if (background && tag) delayed[key] = measure(background,tag,1);
  }
}
process.stdout.write(JSON.stringify({wasm:createHash('sha256').update(bytes).digest('hex'), traces, delayed}));
