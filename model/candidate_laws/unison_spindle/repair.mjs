// Use the Collider's existing sphere kernel for the actual forward services.
import {createInterface} from 'node:readline';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
const {layers, repairPass} = await import(pathToFileURL(
  resolve(process.argv[2], 'docs/arc/kernel/sphere.js')));
let schedule;
for await (const line of createInterface({input: process.stdin})) {
  const {order, visits, start, coins} = JSON.parse(line);
  if (order) schedule = layers(order, visits);
  const loads = Uint8Array.from(start), codes = new Uint8Array(3 * start.length);
  repairPass(loads, schedule, coins, codes);
  console.log(JSON.stringify([[...loads], [...codes]]));
}
