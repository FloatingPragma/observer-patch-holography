/** Infer the spacing of four local electric records using the Collider's single-face reader. */
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve, join} from 'node:path';
import {pathToFileURL} from 'node:url';

const [collider, manifestPath] = process.argv.slice(2);
if (!manifestPath) throw Error('Usage: node measure.mjs <Collider repository> <level202-r3000/manifest.json>');
function checked(path, digest) {
  const bytes = readFileSync(path);
  assert.equal(createHash('sha256').update(bytes).digest('hex'), digest);
  return bytes;
}
const kernelPath = resolve(collider, 'docs/LSS/electric-field.js');
const kernelDigest = '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6';
checked(kernelPath, kernelDigest);
const {ElectricField, rational: Q, showFraction} = await import(pathToFileURL(kernelPath));
const manifestDigest = '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47';
const cameraDigest = 'b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4';
const manifest = JSON.parse(checked(manifestPath, manifestDigest));
const camera = JSON.parse(checked(join(collider, 'docs/LSS/data/player-electric/face.json'), cameraDigest));
assert.equal(camera.run, manifest.run);
assert.equal(camera.release, manifest.release);
const face = [1597173416, 1597173419, 1597173417, 1597173462, 1597173463, 1597173460];
const nodes = new Map(camera.nodes.map(row => [row[0], row]));
const edges = face.map((owner, i) => [owner, face[(i + 1) % face.length]]);
for (const [a, b] of edges) {
  for (const [u, v] of [[a,b], [b,a]]) {
    const row = nodes.get(u);
    const slot = row[4].indexOf(v);
    const rank = row[7][slot];
    assert.ok(slot >= 0 && Number.isInteger(rank) && rank > 0 && rank < 255, 'Unenrolled seam');
  }
}
const add = (a,b) => Q(a.n*b.d + b.n*a.d, a.d*b.d);
const twice = a => Q(2n*a.n, a.d);
function decoder(word) {
  const [a,b,c,d] = word;
  const triples = [[a,b,c], [b,c,d]];
  const visible = triples.find(([, middle]) => middle.n !== 0n);
  if (!visible) return null;
  const [left, middle, right] = visible;
  const sum = add(left, right);
  const cosine = Q(sum.n * middle.d, sum.d * 2n * middle.n);
  for (const [before, centre, after] of triples) {
    const predicted = twice(Q(cosine.n*centre.n, cosine.d*centre.d));
    if (showFraction(add(before,after)) !== showFraction(predicted)) return null;
  }
  let denominator = cosine.d;
  let stride = 0;
  while (denominator % 3n === 0n) { denominator /= 3n; stride++; }
  if (denominator !== 1n) return null;
  // Reject other rationals with a power of three as their denominator.
  let prev = 1n, numerator = 2n;
  for (let k = 2; k <= stride; k++) [prev, numerator] = [numerator, 4n*numerator - 9n*prev];
  if (cosine.n !== (stride ? numerator : 1n)) return null;
  return {stride, marker: showFraction(cosine)};
}

function acquire(intervals, amplitude, hiddenStart, magnetic) {
  const field = new ElectricField(edges, [face], edges.map(([a,b]) => [a,b,Q(amplitude)]));
  field.faces.values().next().value.magnetic = Q(magnetic);
  for (const owner of face) assert.equal(field.enclosed([owner]).n, 0n);
  for (let i = 0; i < hiddenStart; i++) field.step();
  const records = [[], []];
  function record() {
    records[0].push(field.read(...edges[0]));
    records[1].push(field.read(edges[3][1], edges[3][0]));
  }
  record();
  for (const wait of intervals) {
    for (let i = 0; i < wait; i++) field.step();
    record();
  }
  return records;
}

const trials = [];
for (const [label, intervals, amplitude, start, expected, magnetic = 0] of [
  ...[1,2,3,4,5,6,7,8].map(k => ['constant', [k,k,k], 1, (5*k+1)%7, k]),
  ['different intervals', [1,2,1], 1, 2, null],
  ['blank', [1,1,1], 0, 1, null],
  ['zero second sample', [1,1,1], 1, 0, 1, -1],
]) {
  const records = acquire(intervals, amplitude, start, magnetic);
  if (magnetic === -1) assert.equal(records[0][1].n, 0n);
  const estimates = records.map(decoder);
  for (const result of estimates) assert.equal(result?.stride ?? null, expected);
  trials.push({label, source_amplitude_thirds: amplitude, initial_magnetic: magnetic, retained_readings_thirds: records.map(xs=>xs.map(showFraction)),
               decoded: estimates, acquisition_control: {start, intervals}});
}
console.log(JSON.stringify({release: manifest.release, run: manifest.run, manifest_sha256: manifestDigest,
  camera_sha256: cameraDigest, collider_field_sha256: kernelDigest, face,
  receiver_ports_oriented: [edges[0], [edges[3][1], edges[3][0]]], trials}, null, 2));
