// Recompute the polarization drive with the standalone Collider arithmetic.
// Inputs are the delivered layout, first comparison differences and transfers.
import { readFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
import { resolve } from 'node:path';

const kernel = name => import(pathToFileURL(resolve(process.argv[2], 'docs/kernel', name)));
const { appointments } = await kernel('candidate.js');
const { setup } = await kernel('weave.js');
const { Mesh, central, channels } = await kernel('connection.js');
const { Loom } = await kernel('loom.js');

const { layout, contrast, current } = JSON.parse(readFileSync(0, 'utf8'));
const transfersOnly = process.argv[3] === 'transfers';
const meetings = appointments(layout);
const { port } = setup(layout, meetings);
const mesh = new Mesh(layout, meetings);
const n = mesh.seams;
const count = mesh.size;
if (contrast.length !== n) throw new Error('incomplete first contrast');
let links = Loom.prototype.turns.call({ port }, contrast, new Float64Array(n));
let electric = new Float64Array(50 * n);
const history = [];
for (const flux of current) {
  if (flux.length !== n) throw new Error('incomplete transfer report');
  const loops = new Float64Array(50 * count);
  const gradient = new Float64Array(50 * n);
  mesh.evaluate(links, loops, gradient);
  const next = new Float64Array(50 * n);
  const after = new Float64Array(50 * n);
  mesh.step(links, electric, flux, gradient, next, after);
  if (transfersOnly) {
    const active = [];
    for (let e = 0; e < n; e++) {
      if (flux[e] !== 0) active.push([e, ...links.subarray(50 * e, 50 * (e + 1))]);
    }
    history.push(active);
  } else {
    const fields = channels(loops, count, new Float64Array(4 * count));
    const force = process.argv[3] === 'meters' ? Array.from(fields) : Array.from({ length: count }, (_, i) =>
      (2 * fields[4 * i + 1] - 3 * fields[4 * i + 3]) / 5);
    history.push([force, Array.from(central(after, n, new Float64Array(n)))]);
  }
  links = next;
  electric = after;
}
process.stdout.write(JSON.stringify(history));
