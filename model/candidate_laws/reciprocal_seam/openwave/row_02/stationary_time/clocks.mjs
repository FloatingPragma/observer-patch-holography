// A single balanced magnetic change at launch. Only the free face step follows.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const path = resolve(process.argv[2], 'sphere-field.js');
assert.equal(createHash('sha256').update(readFileSync(path)).digest('hex'),
  'f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e');
const {SphereField} = await import(pathToFileURL(path));
const {chart, starts} = JSON.parse(readFileSync(0, 'utf8'));
const q = (n,d=1) => ({n:BigInt(n), d:BigInt(d)});
const shots = [];
for (const [label, [x,y]] of Object.entries(starts)) {
  for (const [a,b] of [[0,0],[1,0],[0,1],[1,1]]) {
    const field = new SphereField(chart).kickSeam(0,q(x)).kickSeam(1,q(y));
    // Faces (0,1) share a seam, as do (4,5). Equal and opposite integrated flux.
    field.kickFace(0,q(-a)).kickFace(1,q(a)).kickFace(4,q(-b)).kickFace(5,q(2*b));
    const samples = [];
    for (let i=0; i<=2; i++) {
      if (i) field.step(q(1,3));
      samples.push([0,2].map(index=>{
        const {n,d} = field.seam(index);
        return String(n)+'/'+String(d);
      }));
    }
    shots.push({label, a, b, samples});
  }
}
console.log(JSON.stringify(shots));
