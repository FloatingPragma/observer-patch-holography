// Exact conditional means on fresh replicas, with no hand-written propagation.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2], 'docs/LSS');
function checked(name, digest) {
  const bytes = readFileSync(resolve(base, name));
  assert.equal(createHash('sha256').update(bytes).digest('hex'), digest, name);
  return bytes;
}
const wasm = checked('engine/lss.wasm', '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js', '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, rational:R, showFraction:show} =
  await import(pathToFileURL(resolve(base, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {A, arms, charts} = JSON.parse(readFileSync(0, 'utf8'));

function read(field, x) {
  const f = field.read(A,x);
  assert.deepEqual(field.read(x,A), R(-f.n,f.d));
  return show(f);
}
function calibration({links, faces}, x) {
  // exp(-i E_Ax) on blank copies shifts face flux by -kappa M^T e_Ax.
  // Use only the blank-subtracted field. Each area here is one.
  const field = new ElectricField(links,faces);
  for (const f of field.faces.values()) {
    assert.equal(f.edges.length,6);
    for (const [key, sign] of f.edges) {
      if (key === [A,x].join('_')) f.magnetic = R(-18n * sign);
    }
  }
  return [1,2,3].map(() => { field.step(); return read(field,x); });
}
function observe({x, labels}) {
  const {links,faces} = charts[0];
  const initial = links.map(([i,j,e]) => [i,j,R(...e.split('/'))]);
  const traces = {};
  for (let k=0; k<4; ++k) {
    const field = new ElectricField(links,faces,initial);
    const stocks = new Map(Object.entries(labels).map(([i,s]) => [BigInt(i),s]));
    const cuts = () => {
      for (const [i,s] of stocks) assert.deepEqual(field.enclosed([i]),R([0,1,1,1,0,-3,-3][s]));
    };
    cuts();
    const {before,term} = field.compare(kernel,'repair',stocks,A,x,k);
    assert.deepEqual(before,[6,0]);
    assert.equal(Math.abs(term.amplitudeHalves),1);
    const row = [0,1,2].map(t => {
      if (t) field.step();
      cuts();
      return read(field,x);
    });
    const d = term.changeThirds;
    if (traces[d]) assert.deepEqual(traces[d],row);
    traces[d] = row;
  }
  return {x, traces, kicks:charts.map(chart => calibration(chart,x))};
}
console.log(JSON.stringify(arms.map(observe)));
