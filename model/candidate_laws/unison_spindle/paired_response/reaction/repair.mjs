// The existing Collider orders appointments. Both ends retain their last words.
import {createInterface} from 'node:readline';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {strict as assert} from 'node:assert';
const {layers} = await import(pathToFileURL(resolve(process.argv[2], 'docs/kernel/sphere.js')));
const price = Number(process.argv[3]);
assert(price === 0 || price === 0.25);
let schedule, last;
for await (const line of createInterface({input: process.stdin})) {
  const {order, visits, start, coins} = JSON.parse(line);
  if (order) schedule = layers(order, visits);
  const codes = new Uint8Array(start.length * 3);
  for (const batch of schedule) {
    for (let k = 0; k < batch.length; k += 5) {
      const [edge, i, j, u, v] = batch.subarray(k, k + 5);
      const a = start[i], b = start[j];
      let s = Math.sign(b - a), cost = Math.abs(b - a) === 2 ? -price : 0;
      if (a === 1 && b === 1 && last) {
        const word = last[3*i+u];
        if (word % 9 === 4 && Math.abs(Math.floor(word/27) - Math.floor(word/9)%3) === 2) {
          s = Math.floor(word/27) - 1;
          cost = price;
        }
      }
      const [lo, hi, rank] = coins[edge];
      const accepted = s*(lo-hi) > 0 && -3*Math.log(rank) > 1+s*(lo+hi)/2+6*cost;
      const delta = accepted ? s : 0;
      const x = start[i] += delta, y = start[j] -= delta;
      codes[3*i+u] = 27*a + 9*b + 3*x + y;
      codes[3*j+v] = 27*b + 9*a + 3*y + x;
    }
  }
  last = codes;
  console.log(JSON.stringify([start, [...codes]]));
}
