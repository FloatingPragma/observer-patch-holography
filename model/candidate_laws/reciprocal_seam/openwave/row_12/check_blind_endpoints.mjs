// Independently replay the frozen matter predictions through the LDC JS field and Rust WASM kernel.
// Run from RER with node model/candidate_laws/reciprocal_seam/openwave/row_12/check_blind_endpoints.mjs ../large-defect-collider
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const lss = resolve(process.argv[2] ?? '../large-defect-collider', 'docs', 'LSS');
const fieldJS = join(lss, 'electric-field.js');
const wasm = readFileSync(join(lss,'engine/lss.wasm'));
assert.equal(sha(wasm),'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
assert.equal(sha(readFileSync(fieldJS)),'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, rational} = await import(pathToFileURL(fieldJS));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const predictions = readFileSync(new URL('blind-endpoint-predictions.json', import.meta.url));
const {admissions, local_icosahedron_edges: internal} = JSON.parse(predictions);
const report = JSON.parse(readFileSync(new URL('blind-endpoint-selection.json', import.meta.url)));
assert.equal(sha(predictions),report.predictions_sha256);
assert.equal(admissions.length,report.admissions.length);

function thirds(read) {
  assert.equal(read.d,1n);
  return Number(read.n);
}

function exercise(appointment, observed, colourA, colourB, op) {
  const owners = [appointment.source,appointment.receiver];
  const key = (row,p) => BigInt(row)*12n+BigInt(p);
  const state = new Map(), edgeMap = new Map(), init = [];
  const enroll = (u,v) => {
    const edge = u<v ? [u,v] : [v,u];
    edgeMap.set(edge.join(','),edge);
  };
  const mouths = [];
  const homes = [];
  for (const [i,owner] of owners.entries()) {
    const local = Array.from({length:12},(_,p)=>key(owner.row,p));
    homes.push(local);
    for (const [p,q] of internal) enroll(local[p],local[q]);
    for (const [p,row,q] of owner.gateways) enroll(local[p],key(row,q));
    for (const [p,site] of local.entries()) {
      const stock = p===owner.lower_weak_port ? 5 : owner.colour_ports.includes(p) ? [colourA,colourB][i] : 4;
      state.set(site,stock);
      if (stock>=1 && stock<=3) init.push([site,local[owner.lower_weak_port],rational(1)]);
    }
    mouths.push(local[owner.gate_port]);
  }
  const signOrder = (a,b) => a<b ? -1 : a>b ? 1 : 0;
  const edges = [...edgeMap.values()].sort(([a,b],[c,d]) => signOrder(a,c) || signOrder(b,d));
  const field = new ElectricField(edges,[],init);
  const cuts = [...homes,homes.flat()];
  const read = () => cuts.map(cut => field.boundary(cut).map(([a,b,q]) => {
    assert.equal(thirds(q)+thirds(field.read(b,a)),0);
    return thirds(q);
  }));
  function checkBalance() {
    for (const [site,word] of state) {
      assert.equal(thirds(field.enclosed([site])), kernel.electric_charge_thirds(word));
    }
  }
  const before = [...state];
  const fields = () => edges.map(([u,v])=>thirds(field.read(u,v)));
  const openingFields = fields(), openingCuts = read();
  assert.deepEqual(openingCuts.map(a=>a.length),[3,3,4]);
  assert.ok(openingCuts.flat().every(q=>q===0));
  checkBalance();
  const forward = field.compare(kernel,op,state,...mouths,0);
  const expected = op==='exchange' ? observed.coupled_receiver_change_thirds : 0;
  assert.equal(thirds(forward.peer),expected);
  assert.equal(thirds(forward.outward)+expected,0);
  checkBalance();
  assert.deepEqual(read(), op==='exchange' ? observed.outward_cut_electrodes_thirds : openingCuts);
  field.compare(kernel,op,state,...mouths,0);
  assert.deepEqual([...state],before);
  assert.deepEqual(fields(),openingFields);
}

let trials=0;
for (const [i,appointment] of admissions.entries()) {
  const observed=report.admissions[i];
  assert.deepEqual([appointment.source.row,appointment.receiver.row],[observed.source_row,observed.receiver_row]);
  const bases = appointment.gate_charges_thirds.map(q => q===1 ? [1,2,3] : [1]);
  for (const a of bases[0]) for (const b of bases[1]) for (const op of ['repair','withhold','exchange']) {
    exercise(appointment,observed,a,b,op);
    ++trials;
  }
}
// A double and vacuum are the registered charge-moving primary guard. A parked
// repair implementation would pass every primary blank on the all-single assays.
const control = new ElectricField([[0n,1n]]);
const strict = control.compare(kernel,'repair',new Map([[0n,6],[1n,0]]),0n,1n,0);
assert.equal(thirds(strict.outward),3);
assert.equal(thirds(strict.peer),-3);
console.log(`LDC/WASM reproduced ${admissions.length} booked apertures in ${trials} basis/operation trials and passed the +e primary guard control.`);
