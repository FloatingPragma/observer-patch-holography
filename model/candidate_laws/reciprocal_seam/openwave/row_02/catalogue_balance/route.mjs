// Replay the native columns on measured appointments. Detector records are
// signed changes at named owners. Stock labels check calibration and inverses.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [root, flag] = process.argv.slice(2);
if (!root || (flag && flag !== '--verify')) throw Error('route.mjs COLLIDER [--verify]');
const base = resolve(root, 'docs/LSS');
const files = {
  'data/excitations/level202-r7904-weak-two-hop.json': 'eb46716e665c71c0141014043adaa9b30663a5409192c0601cfdad9d7bd99d99',
  'engine/lss.wasm': '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916',
  'electric-field.js': '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6'
};
const [source, wasm] = Object.entries(files).map(([name, hash]) => {
  const data = readFileSync(resolve(base, name));
  assert.equal(createHash('sha256').update(data).digest('hex'), hash, name);
  return data;
});
const {ElectricField, materialTerms, rational} = await import(pathToFileURL(resolve(base,'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const data = JSON.parse(source);
const lead = 79044661257994;
const q = s => kernel.electric_charge_thirds(s);
const integer = v => { assert.equal(v.d, 1n); return Number(v.n); };
const columns = (op, a, b) => materialTerms(kernel,op,a,b);
const stocks = Array.from({length:7},(_,i)=>i);

// The calibration includes every strict refusal. The charge-only control
// skips the guard on a fresh copy. A quiet contact leaves both inputs intact.
function probe(field, bank, x, blank, guard='repair') {
  assert.equal(bank.get(blank), 0);
  const terms = columns(guard,bank.get(x),0);
  assert.equal(terms.reduce((s,t)=>s+t.amplitudeHalves**2,0),4);
  if (terms.every(t=>t.collar !== null)) return null;
  const opening = [...bank];
  assert.equal(terms.length,1);
  const contact = field.compare(kernel,guard,bank,x,blank,0);
  assert.equal(contact.term.collar,null);
  assert.equal(contact.term.changeThirds,0);
  assert.deepEqual([...bank],opening);
  const move = field.compare(kernel,'exchange',bank,x,blank,0);
  const delta = integer(move.outward)-integer(move.prior);
  assert.equal(integer(move.outward)+integer(move.peer),0);
  const undo = field.compare(kernel,'exchange',bank,x,blank,0);
  assert.deepEqual(undo.outward,move.prior);
  assert.deepEqual([...bank],opening);
  return delta;
}
const calibration = stocks.map(s => {
  const read = op => probe(new ElectricField([[1n,2n]]),new Map([[1n,s],[2n,0]]),1n,2n,op);
  return {stock:s, guarded:read('repair'), bypass:read('withhold')};
});
assert.deepEqual(calibration.map(r=>r.guarded),[0,-1,-1,-1,0,3,null]);
assert.deepEqual(calibration.filter(r=>r.bypass===3).map(r=>r.stock),[5,6]);

// Inventory for the energy ambiguity. A double contributes two weak units.
const weak = s => [0,0,0,0,1,1,2][s];
const support = {};
for (const op of ['repair','exchange','withhold']) {
  let count = 0;
  for (const i of stocks) for (const j of stocks) {
    const terms = columns(op,i,j);
    assert.equal(terms.reduce((s,t)=>s+t.amplitudeHalves**2,0),4);
    for (const t of terms) {
      assert.equal(weak(i)+weak(j),weak(t.left)+weak(t.right));
      assert.equal(t.changeThirds,q(t.left)-q(i));
      assert.equal(t.changeThirds,q(j)-q(t.right));
      count++;
    }
  }
  support[op] = count;
}

function replay(row, start, coin, lower, ops, extra=false, opening=0) {
  const [a,h,b,c,u,v] = row.stations.map(s=>BigInt(s.station));
  const bank = new Map([[a,start],[h,6-start],[b,extra?5:0],[c,0],[u,0],[v,0]]);
  const links = [[a,b],[b,c]];
  const field = new ElectricField([[a,h],...links,[b,u],[c,v]],[],[[a,b,rational(opening)]]);
  const branch = columns('repair',start,6-start).findIndex(t=>t.coin===coin && t.left===(lower?5:4));
  const birth = field.compare(kernel,'repair',bank,a,h,branch);
  assert.equal(birth.term.amplitudeHalves**2,1);
  const original = [...bank];
  const order = extra ? [1,0] : [0,1];
  const read = () => links.map(([l,r])=>{
    const x = integer(field.read(l,r));
    assert.equal(x+integer(field.read(r,l)),0);
    return x;
  });
  const operate = j => {
    const [l,r] = links[j];
    assert.equal(columns(ops[j],bank.get(l),bank.get(r)).length,1);
    field.compare(kernel,ops[j],bank,l,r,0);
  };
  const before = read();
  order.forEach(operate);
  const after = read();
  const receivers = [probe(field,bank,b,u),probe(field,bank,c,v)];
  const tagCount = receivers.filter(d=>d===3).length;
  order.reverse().forEach(operate);
  assert.deepEqual([...bank],original);
  assert.deepEqual(read(),before);
  assert.deepEqual(field.read(a,h),birth.outward);
  assert.equal(probe(field,bank,b,u),extra?3:0);
  assert.equal(probe(field,bank,c,v),0);
  const norm2 = xs => xs.reduce((s,x)=>s+x*x,0);
  return {birthThirds:integer(birth.outward),before,after,receivers,tagCount,
          work36:norm2(after)-norm2(before),restEnergy:null};
}

const seen = new Set();
const selected = [];
const settings = {};
let replays = 0;
for (const row of data.sources) {
  for (const s of row.stations) {
    assert.ok(!seen.has(s.station));
    seen.add(s.station);
  }
  const r = row.original_birth_and_booking;
  for (const start of [0,6]) for (const coin of [0,1]) for (const lower of [false,true]) {
    for (const [name, ops] of Object.entries(data.arms)) {
      const out = replay(row,start,coin,lower,ops);
      const key = [start,Number(lower),name].join('/');
      settings[key] ??= out;
      assert.deepEqual(out,settings[key]);
      if (coin===0 && name==='two_exchanges' && start===3*row.stations[0].initial_load &&
          out.birthThirds===r.first_primary_flux_thirds) {
        assert.equal(out.after[0],r.booked_outward_thirds);
        assert.equal(r.booked_outward_thirds+r.receiver_outward_thirds,0);
        assert.equal(r.booked_returned_thirds,0);
        assert.equal(r.receiver_returned_thirds,0);
        selected.push({id:row.component_id,offsets:row.stations.map(s=>s.offset),
          rows:row.stations.map(s=>s.row),sharpThirds:r.first_settled_charge_thirds,
          birthThirds:out.birthThirds,firstOut:r.booked_outward_thirds,
          replayFarProbe:out.receivers[1]});
      }
      replays++;
    }
  }
}
assert.equal(selected.length,14);
const negatives = selected.filter(s=>s.sharpThirds===-3);
assert.equal(negatives.length,5);
const first = data.sources.find(row=>row.component_id===lead);
const leadArm = (name, extra=false, opening=0) =>
  replay(first,6,0,true,data.arms[name],extra,opening);
const one = leadArm('park_at_first_receiver');
const two = leadArm('two_exchanges');
const reversed = leadArm('two_exchanges',true);
assert.deepEqual(two.after,reversed.after);
assert.deepEqual([two.tagCount,reversed.tagCount],[1,2]);
const pairs = [];
for (const s of negatives) for (const t of negatives) if (s.id<t.id) {
  // One simultaneous meter on two disjoint routes. No face steps or
  // connecting drive. Use all the electric links of both route apertures.
  const sites = [s,t].map(x=>{
    const row = data.sources.find(r=>r.component_id===x.id);
    return {ids:row.stations.map(z=>BigInt(z.station)),start:3*row.stations[0].initial_load};
  });
  const field = new ElectricField(sites.flatMap(({ids:[a,h,b,c,u,v]}) =>
    [[a,h],[a,b],[b,c],[b,u],[c,v]]));
  const bank = new Map(sites.flatMap(({ids:[a,h,b,c,u,v],start}) =>
    [[a,start],[h,6-start],[b,0],[c,0],[u,0],[v,0]]));
  for (const {ids:[a,h,b],start} of sites) {
    const branch = columns('repair',start,6-start).findIndex(t=>t.coin===0 && t.left===5);
    field.compare(kernel,'repair',bank,a,h,branch);
    field.compare(kernel,'exchange',bank,a,b,0);
  }
  const readings = sites.flatMap(({ids:[a,,b,c]})=>[integer(field.read(a,b)),integer(field.read(b,c))]);
  const joint = readings.reduce((n,x)=>n+x*x,0);
  const tags = sites.flatMap(({ids:[,,b,c,u,v]})=>[probe(field,bank,b,u),probe(field,bank,c,v)])
    .filter(r=>r===3).length;
  assert.equal(joint,two.work36);
  assert.equal(tags,2);
  pairs.push({ids:[s.id,t.id],readings,jointWork36:joint,tagCount:tags});
}
const result = {
  release:data.release,run:data.run,manifest:data.native_manifest_sha256,files,
  units:'Thirds of e. Receivers B,C report probe changes or null for strict refusal. work36 is a difference of squared route readings. No total calorimeter.',
  lead,calibration,support,selected,replays,
  key:'Initial source stock (0 vacancy or 6 double) / lower (0 no or 1 yes) / route. Each result agrees for both coins on all 14 geometries.',
  settings,pairs,leadControls:{one,two,reversed,openingMinusThree:leadArm('park_at_first_receiver',false,-3)}
};
const output = JSON.stringify(result,null,2)+'\n';
if (flag) {
  assert.equal(readFileSync(new URL('route.json',import.meta.url),'utf8'),output,'Route receipt differs');
  console.log('Verified',replays,'route alternatives,',pairs.length,'disjoint pairs and the same-link control.');
} else process.stdout.write(output);
