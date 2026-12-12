// Check the projected values against an independent evolution of every seam.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';

const {SphereField} = await import(pathToFileURL(process.argv[2]));
const value = n => ({n:BigInt(n), d:1n});
function check(n, den, text) {
  const [a, b = '1'] = text.split('/');
  assert.equal(n * BigInt(b), den * BigInt(a));
}
for (const {p,d,steps} of JSON.parse(readFileSync(0))) {
  const {left,right,corners,e,taps} = p;
  const site = taps.findIndex(t => t[0] === 1596276371 && t[3] === 1596276369);
  assert.deepEqual(corners.slice(0,2), [12,6]);
  const f = new SphereField({left,right,corners,faces:corners.length}).load(e.map(value));
  for (const [i,{writes,x,y,contact}] of steps.entries()) {
    // Pulse out, wait, return. Then batch 1 immediately on this same cut.
    if (i === 1 || i >= 3) f.step();
    for (const [k,w] of writes) f.kickSeam(k,value(w));
    check(f.E.reduce((s,v,k) => s + v * BigInt(d[k]),0n), f.den, x);
    check(2n*(f.b[0]-f.b[1]), f.den, y);
    check(f.E[site],f.den,contact);
  }
}
