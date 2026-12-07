// Read the current Collider kernel and fixtures, independent of the Python implementation.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const root=pathToFileURL(resolve(process.argv[2])+'/');
const file=(path)=>readFileSync(new URL(path,root));
const hash=(bytes)=>createHash('sha256').update(bytes).digest('hex');
const wasm=file('docs/LSS/engine/lss.wasm');
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const fieldPath='docs/LSS/electric-field.js';
const cameraPath='docs/LSS/player-camera.js';
const {ElectricField,rational,showFraction,materialTerms}=await import(new URL(fieldPath,root));
const {decodeCamera}=await import(new URL(cameraPath,root));
const charges=Array.from({length:7},(_,i)=>kernel.electric_charge_thirds(i));
const incident=[-3,0,3];
const matrix=[];
for(const operation of ['repair','exchange','withhold']){
  for(let a=0;a<7;a++)for(let b=0;b<7;b++){
    const terms=materialTerms(kernel,operation,a,b);
    for(const f of incident)for(const [n,t] of terms.entries()){
      const field=new ElectricField([[0,1]],[],[[0,1,rational(f)]]);
      const got=field.compare(kernel,operation,new Map([[0n,a],[1n,b]]),0,1,n);
      assert.equal(showFraction(got.outward),String(f+t.changeThirds));
      assert.equal(showFraction(got.peer),String(-f-t.changeThirds));
      matrix.push([operation,a,b,f,n,t.left,t.right,t.amplitudeHalves,t.coin,t.collar,Number(showFraction(got.outward))]);
    }
  }
}

// These all end with the original stocks and every original field word. No face step
// or path-selective field operation is used. A separate detector consumes the amplitudes.
const edges=[[0,1],[1,7],[7,0]];
const loop=[];
for(const k of incident)for(const s of [1,2,3,4,5]){
  const field=new ElectricField(edges,[[0,1,7]],edges.map(([a,b])=>[a,b,rational(k)]));
  const stocks=new Map([[0n,s],[1n,4],[7n,4]]);
  let amp=1;
  const changes=[];
  for(const [a,b] of edges){
    const got=field.compare(kernel,'exchange',stocks,a,b,0);
    amp*=got.term.amplitudeHalves/2;
    changes.push(got.term.changeThirds);
  }
  // The trip moves a charged stock round the loop and deposits a circulation.
  // Read the first history, then return with its inverse before interference.
  const circulation=edges.map(([a,b])=>Number(showFraction(field.read(a,b))));
  for(const [a,b] of edges.slice().reverse()){
    const got=field.compare(kernel,'exchange',stocks,a,b,0);
    amp*=got.term.amplitudeHalves/2;
  }
  assert.deepEqual(Array.from(stocks.values()),[s,4,4]);
  assert.deepEqual(edges.map(([a,b])=>Number(showFraction(field.read(a,b)))),[k,k,k]);
  loop.push({k,stock:s,changes,circulation,round_trip_amplitude:amp});
}

const faceBytes=file('docs/LSS/data/player-electric/face.json');
const face=decodeCamera(JSON.parse(faceBytes));
const rank10=face.gateways.find(g=>g.a===1597173462&&g.b===1597173463);
assert.equal(rank10.rank,10);
assert.ok(rank10.strict);
const endpoints=[rank10.a,rank10.b].map(id=>face.cells.find(c=>c.offset===id));
const archive={run:face.run,release:face.release,camera_sha256:hash(faceBytes),
  birth:{endpoints:endpoints.map(c=>c.offset),archive_rows:rank10.archiveRows,
    slots:[rank10.slot_a,rank10.slot_b],rank:rank10.rank,receipts:rank10.receipts,
    currents:[rank10.outward,-rank10.outward],electrics:endpoints.map(c=>c.electric)}};

// A neutral closed preparation with independently fixed references could constrain the
// absolute offset. The entire shipped Level 2 camera lets us check whether this is such a preparation.
const level2Bytes=file('docs/LSS/data/player-electric/birth-level2.json');
const level2=decodeCamera(JSON.parse(level2Bytes));
const directory=new Map(level2.cells.map(c=>[c.offset,c]));
const unseen=new Set(directory.keys()), components=[];
while(unseen.size){
  const first=Math.min(...unseen), pending=[first];
  unseen.delete(first);
  for(let i=0;i<pending.length;i++){
    for(const peer of directory.get(pending[i]).neighbors){
      if(peer.enrolled && unseen.delete(peer.offset))pending.push(peer.offset);
    }
  }
  const cells=pending.map(id=>directory.get(id));
  const loads=cells.map(c=>c.initial_load??c.neighbors.filter(n=>n.enrolled)
    .sort((a,b)=>a.service_rank-b.service_rank).map(n=>n.service_receipt&3)[0]??null);
  const load=loads.some(n=>n===null)?null:loads.reduce((a,b)=>a+b,0);
  const initial=cells.reduce((n,c)=>n+c.electric[5],0);
  const settled=cells.reduce((n,c)=>n+c.electric[6],0);
  assert.equal(initial,settled);
  components.push({first,owners:cells.length,load,initial,settled});
}
console.log(JSON.stringify({kernel_sha256:hash(wasm),reader_sha256:hash(file(fieldPath)),
  camera_decoder_sha256:hash(file(cameraPath)),charges,matrix,loop,archive,
  level2:{camera_sha256:hash(level2Bytes),components}}));
