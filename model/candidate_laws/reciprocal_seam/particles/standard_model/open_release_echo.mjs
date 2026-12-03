/** Two independently absorbed optical legs on the booked Level 13 survey. */
import {readFile} from 'node:fs/promises';
import {createHash} from 'node:crypto';

const wasm = await readFile('docs/LSS/engine/instruments.wasm');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
let raw = '';
for await (const chunk of process.stdin) raw += chunk;
const {stations, ports, mounts} = JSON.parse(raw);
const horizon = 16;
function check(yes, text) { if (!yes) throw Error(text); }
check(kernel.graph_init(stations.length), 'Invalid survey patch size');
for (const edge of ports) check(kernel.gateway(...edge), 'Invalid reciprocal booking');

function leg(from, to) {
  check(kernel.beam_start(from, to, from, 0, 1), 'Unbooked launch');
  const weights = [0];
  let absorbed = 0;
  for (let t = 1; t <= horizon; t++) {
    kernel.beam_tick();
    weights.push(kernel.first_click_weight(0));
    absorbed += weights[t] + kernel.first_click_weight(1);
  }
  check(absorbed <= 1 + 1e-10, 'Optical detector normalization failure');
  return weights;
}

const echoes = [];
for (const [i, source] of mounts.entries()) {
  for (const target of mounts.slice(i + 1)) {
    const a = stations.indexOf(source), b = stations.indexOf(target);
    check(a >= 0 && b >= 0, 'Mount missing from survey');
    const forward = leg(a, b), back = leg(b, a);
    const delay = echoes.length % 4;
    const weights = Array(2 * horizon + delay + 1).fill(0);
    for (const [i, p] of forward.entries())
      for (const [j, q] of back.entries()) weights[i + j + delay] += p * q;
    check(weights.reduce((sum, x) => sum + x, 0) <= 1 + 1e-10, 'Echo normalization failure');
    echoes.push({stations: [source, target], replyDelay: delay, weights});
  }
}
console.log(JSON.stringify({engine_sha256: createHash('sha256').update(wasm).digest('hex'), echoes}));
