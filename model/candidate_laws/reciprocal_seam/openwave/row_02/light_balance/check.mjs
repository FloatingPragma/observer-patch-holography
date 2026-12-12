// Run from RER with node <path>/check.mjs ../large-defect-collider < aperture.json
// The field is the difference from the matched unbooked copy. Its update
// includes only the supplied hexagons. A boundary link has one face here.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

assert.equal(process.argv.length, 3, 'Usage: node check.mjs COLLIDER');
const base = resolve(process.argv[2], 'docs/LSS');
function checked(name, hash) {
  const bytes = readFileSync(resolve(base, name));
  assert.equal(createHash('sha256').update(bytes).digest('hex'), hash, name);
  return bytes;
}
const wasm = checked('engine/lss.wasm', '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js', '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, rational, showFraction} = await import(pathToFileURL(resolve(base, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;

const {faces, charges, routes} = JSON.parse(readFileSync(0, 'utf8'));
const sites = [...new Set(faces.flat())];
assert.ok(sites.every(Number.isSafeInteger));
assert.equal(sites.length, Object.keys(charges).length);
assert.ok(sites.every(x => [-3, 0, 1].includes(charges[x])));
assert.equal(sites.reduce((s,x) => s + charges[x], 0), 0);
const [a,b,c] = routes[1];
assert.deepEqual(routes, [[a,b],[a,b,c],[b,c]]);
assert.deepEqual([charges[a],charges[b],charges[c]], [-3,0,0]);

const edges = new Map();
for (const face of faces) {
  assert.equal(face.length, 6);
  for (const [i,x] of face.entries()) {
    const y = face[(i+1) % face.length];
    const edge = x < y ? [x,y] : [y,x];
    edges.set(edge.join(','), edge);
  }
}
const sorted = [...edges.values()].sort(([x,y],[u,v]) => x-u || y-v);
const V = 0, L = 5, D = 6;
function trial(path, carrier) {
  // The BC experiment starts at B on a fresh copy. There is no prior AB kick.
  const field = new ElectricField(sorted, faces);
  assert.equal(field.faces.size, faces.length);
  const stocks = new Map([a,b,c].map(x => [BigInt(x), x === path[0] ? carrier : V]));
  const opening = new Map(stocks);
  const readings = () => sorted.map(([x,y]) => showFraction(field.read(x,y)));
  function move(x,y) {
    const {before,term,outward,peer} = field.compare(kernel,'exchange',stocks,x,y,0);
    assert.deepEqual(before, [carrier,V]);
    assert.deepEqual([term.left,term.right,term.changeThirds,term.amplitudeHalves], [V,carrier,3,2]);
    assert.deepEqual(peer, rational(-outward.n,outward.d));
  }
  function checkCuts(at) {
    for (const x of sites) {
      const change = (x === path[0] ? 3 : 0) - (x === at ? 3 : 0);
      assert.deepEqual(field.enclosed([x]), rational(change));
    }
  }
  for (let i=1; i<path.length; ++i) move(path[i-1],path[i]);
  // The dressed AC transposition is AB,BC,AB, in both directions.
  // The unused AB exchange must leave both stocks and the field intact.
  function spare() {
    if (path.length === 2) return;
    const before = readings();
    const {term} = field.compare(kernel,'exchange',stocks,a,b,0);
    assert.deepEqual([term.left,term.right,term.changeThirds,term.amplitudeHalves],[V,V,0,2]);
    assert.deepEqual(readings(),before);
  }
  spare();
  const kick = readings();
  checkCuts(path.at(-1));
  field.step(rational(1,3));
  checkCuts(path.at(-1));
  spare();
  for (let i=path.length-1; i>0; --i) move(path[i],path[i-1]);
  assert.deepEqual(stocks, opening);
  checkCuts(path[0]);
  const magnetic = [...field.faces.values()].map(f => showFraction(f.magnetic));
  return {kick, residual:readings(), magnetic};
}

console.log(JSON.stringify(routes.map(path => {
  const record = trial(path,L);
  assert.deepEqual(trial(path,D), record);
  return record;
})));
