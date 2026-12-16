// Independently check the receipt with the Collider's own primary and release kernels.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

assert.equal(process.argv.length, 3, 'node foundations.mjs PATH_TO_LDC');
const path = name => resolve(process.argv[2], 'docs/LSS', name);
const load = name => import(pathToFileURL(path(name)));
const r = JSON.parse(readFileSync(new URL('foundations.json', import.meta.url)));
const {enrolledSphere} = await load('native-preparation.js');
const {comparisonGate} = await load('v4-player-kernel.js');
const binary = readFileSync(path('engine/lss.wasm'));
const hash = createHash('sha256').update(binary).digest('hex');
assert.equal(hash, JSON.parse(readFileSync(path('engine/module.json'))).sha256);
assert.equal(hash, '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance: {exports: k}} = await WebAssembly.instantiate(binary);
assert.equal(k.electric_abi_version(), 1);
for (const panel of r.spheres) {
  const {wiring, owners} = enrolledSphere({level: panel.level, seed: String(r.seed)});
  assert.equal(owners, panel.owners);
  const links = i => [...wiring.peers.slice(3*i, 3*i+3)].filter(j => j >= 0);
  const unvisited = new Set(Array.from({length: owners}, (_, i) => i));
  const sizes = [];
  let directed = 0;
  while (unvisited.size) {
    const pending = new Set([unvisited.values().next().value]);
    for (const i of pending) {
      unvisited.delete(i);
      for (const j of links(i)) {
        assert.ok(links(j).includes(i));
        directed++;
        pending.add(j);
      }
    }
    sizes.push(pending.size);
  }
  assert.deepEqual(sizes.sort((a,b) => a-b), panel.components);
  assert.equal(directed, 2*(panel.strict + panel.quiet));
  if (panel.level === 1) assert.deepEqual(links(16).sort((a,b) => a-b), [0, 12]);
}
const column = (op, a, b) => Array.from({length: k.electric_term_count(op,a,b)}, (_,i) =>
  Array.from({length: 6}, (_,j) => k.electric_term_value(op,a,b,i,j)));
for (let a=0; a<7; a++) for (let b=0; b<7; b++)
  assert.deepEqual(column(0, a, b), r.writes.columns[7*a+b]);

const near = (a,b) => assert.ok(Math.abs(a-b)<2e-12, a+' vs '+b);
function guide(a,b) {
  const [[x,y,twice,,,delta]] = column(1,a,b);
  assert.deepEqual([x,y,twice],[b,a,2]);
  const gates = comparisonGate([0,delta**2/108],[1,0]);
  let v = [[1,0],[0,0]];
  const hand = [];
  for (let t=0; t<=8; t++) {
    hand.push(v[1][0]**2+v[1][1]**2);
    v = gates.map(({j,rr,ri,tr,ti},i) => [
      rr*v[i][0]-ri*v[i][1]+tr*v[j][0]-ti*v[j][1],
      ri*v[i][0]+rr*v[i][1]+ti*v[j][0]+tr*v[j][1]
    ]);
  }
  return hand;
}
guide(2,1).forEach((p,n)=>near(p,r.contact.hand_at_16[n]));
near(guide(5,0)[1],r.contact.charged_transfer);
near(guide(4,0)[1],.5);
const fair = guide(2,1)[1];
// Supplied controller only. Count every requested placement, including
// those requiring a second booking, on the actual charged-swap columns.
const loads = [0,1,1,1,1,1,2];
let cases = 0, extra = 0;
for (let a=0; a<7; a++) for (let b=0; b<7; b++) for (const side of [0,1]) {
  const total = loads[a]+loads[b];
  let need = false;
  for (let [x,y,,,,delta] of column(0,a,b)) {
    if (loads[[x,y][side]] !== Math.ceil(total/2)) {
      need = true;
      const [[u,v,twice,,,shift]] = column(1,x,y);
      assert.deepEqual([u,v,twice],[y,x,2]);
      x=u; y=v; delta+=shift;
    }
    assert.equal(loads[[x,y][side]],Math.ceil(total/2));
    assert.equal(loads[x]+loads[y],total);
    assert.equal(delta,k.electric_charge_thirds(x)-k.electric_charge_thirds(a));
    assert.equal(-delta || 0,k.electric_charge_thirds(y)-k.electric_charge_thirds(b));
  }
  if (need) extra++;
  cases++;
}
assert.equal(cases, r.assisted_tie.sharp_input_and_bit_cases);
assert.equal(extra, r.assisted_tie.cases_requiring_extra_exchange);
const counts = Array(8).fill(0);
for (let w=0; w<32; w++) {
  const shared = w&1, left = shared^Number((w&6)===6), right = shared^Number((w&24)===24);
  let weight = 1;
  for (let bit=0; bit<5; bit++) weight *= (w>>bit)&1 ? fair : 1-fair;
  counts[4*shared+2*left+right] += 32*weight;
}
counts.forEach((p,i)=>near(p,r.projection.joint_counts[i]));
console.log('Collider verified both graphs, 49 writes, 98 assisted cases, three release probes and 32 branches.',hash);
