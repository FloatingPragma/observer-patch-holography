// Authenticate the actual Level 202 source, aperture and native gate columns
// for the two circuits proposed on stdin. No new bookings are inferred.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import assert from 'node:assert/strict';
import {decodeCamera} from '../../../../../../large-defect-collider/docs/LSS/player-camera.js';
import {materialTerms} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';
const root=new URL('../../../../../../large-defect-collider/docs/LSS/',import.meta.url);
const read=x=>readFileSync(new URL(x,root));
const sha=x=>createHash('sha256').update(x).digest('hex');
const wasm=read('engine/lss.wasm'),kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const raw=read('data/player-electric/face.json');
assert.equal(sha(raw),JSON.parse(read('data/player-electric/manifest.json')).cameras.face.sha256);
const camera=decodeCamera(JSON.parse(raw)), cells=new Map(camera.cells.map(c=>[c.offset,c]));
const enrolled=camera.gateways.filter(g=>g.rank!==null);
const source=enrolled.find(g=>g.a===1597173417 && g.b===1597173422);
assert(source.strict && source.rank===20 && source.outward===-3);
assert.deepEqual([cells.get(source.a).electric[7],cells.get(source.b).electric[7]],[-128,-128]);
const loads=source.receipts.map(x=>x&3);
assert.deepEqual(loads,[0,2]);
const terms=materialTerms(kernel,'repair',0,6);
const retained=terms.filter(x=>x.changeThirds===source.outward);
assert(retained.every(t=>t.left===5 && t.right===4));
assert.equal(retained.reduce((n,t)=>n+t.amplitudeHalves**2,0),2);
const gates={};
for (const op of ['repair','exchange']) gates[op]=[[4,0],[0,4]].map(pair=>{
  const [t]=materialTerms(kernel,op,...pair);
  assert.deepEqual([t.amplitudeHalves,t.changeThirds,t.collar,t.coin],[2,0,null,null]);
  return [t.left,t.right];
});
assert.deepEqual(gates.repair,[[4,0],[0,4]]);
assert.deepEqual(gates.exchange,[[0,4],[4,0]]);
const rings=JSON.parse(readFileSync(0,'utf8')).map(ring=>{
  assert.equal(new Set(ring).size,ring.length);
  assert.equal(ring[0],source.b);assert(!ring.includes(source.a));
  return ring.map((a,i)=>{
    const b=ring[(i+1)%ring.length];
    const g=enrolled.find(g=>g.a===Math.min(a,b) && g.b===Math.max(a,b));
    assert(g);
    const first=g.a===a, slot=first?g.slot_a:g.slot_b, back=first?g.slot_b:g.slot_a;
    const booked=cells.get(a).electric[7]===slot;
    assert.equal(booked,cells.get(b).electric[7]===back);
    return {sites:[a,b],slots:[slot,back],ports:first?[g.port_a,g.port_b]:[g.port_b,g.port_a],
      serviceRank:g.rank,bookedInArchive:booked};
  });
});
process.stdout.write(JSON.stringify({cameraSHA256:sha(raw),wasmSHA256:sha(wasm),source,
  selectedNeutralHome:source.b,sourceBookedSlots:[-128,-128],stockGateOutputs:gates,rings}));
