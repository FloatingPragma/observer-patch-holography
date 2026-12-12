// Check the booked material and electric histories without calling the Python replay.
// With --archive, independently rebuild the service schedule from both gateway rows.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options:{archive:{type:'string'}, ldc:{type:'string'}}});
const local = name => fileURLToPath(new URL(name, import.meta.url));
const source = JSON.parse(readFileSync(local('../contrast_routing/source.json')));
const record = JSON.parse(readFileSync(local('readings.json')));
const engine = join(resolve(values.ldc ?? local('../../../../../../../large-defect-collider')), 'docs/LSS');
const digest = 'af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3';
assert.deepEqual([record.release,record.manifest,source.inputs['manifest.json'],source.owners],
                 ['20261203-electric-seams-v1',digest,digest,80]);

function checked(dir, name, pin) {
  const bytes = readFileSync(join(dir,name));
  assert.equal(createHash('sha256').update(bytes).digest('hex'),pin,name);
  return bytes;
}

function rebuild(archive) {
  const root = join(archive,'level1');
  const m = JSON.parse(checked(root,'manifest.json',digest));
  assert.deepEqual([m.release,m.run,m.owners],[record.release,'level1',80]);
  const read = name => checked(root,'material/'+name,m.files['level1/material/'+name].sha256);
  const adj=read('neighbors.u32'), rows=read('rows.u8'), back=read('reverse.u8');
  const schedule=[];
  for (let a=0; a<m.owners; a++) for (let s=0; s<3; s++) {
    const i=3*a+s, b=adj.readUInt32LE(4*i), t=back[i];
    assert.deepEqual([adj.readUInt32LE(4*(3*b+t)),back[3*b+t]],[a,s]);
    if (a>=b || !(rows[48*a+7]&(1<<s)) || !(rows[48*b+7]&(1<<t))) continue;
    const rank=rows.readUInt16LE(48*a+8+2*s);
    assert.ok(rank>0 && rank===rows.readUInt16LE(48*b+8+2*t));
    schedule.push([rank,a,b,rows[48*a+4+s],rows[48*b+4+t]]);
  }
  return schedule.sort(([r,a,b],[t,c,d])=>r-t||a-c||b-d);
}

const schedule=values.archive ? rebuild(values.archive) : record.schedule;
assert.deepEqual(schedule,record.schedule);
const sortEdge=([a,b],[c,d])=>a-c||b-d;
const edges=schedule.map(([,a,b])=>[a,b]).sort(sortEdge);
assert.equal(edges.length,105);
assert.deepEqual(edges,[...source.edges].sort(sortEdge));
const wasm=checked(engine,'engine/lss.wasm',source.inputs['engine/lss.wasm']);
checked(engine,'electric-field.js',source.inputs['electric-field.js']);
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField,rational}=await import(pathToFileURL(join(engine,'electric-field.js')));
const raw=r=>{assert.equal(r.d,1n);return Number(r.n);};
const cuts=[[1],[3],[25],[66],[1,3],[25,66]];

function prepare() {
  const w=new Map(Array.from({length:80},(_,i)=>[BigInt(i),0]));
  const f=new ElectricField(edges);
  for (const [p,sites] of [[1,[0,18,16]],[25,[27,28,67]]]) {
    w.set(BigInt(p),6);
    const parent=new Map([[p,null]]);
    for (const h of parent.keys()) for (const pair of edges) if (pair.includes(h)) {
      const other=pair[0]+pair[1]-h;
      if (!parent.has(other)) parent.set(other,h);
    }
    for (const [i,owner] of sites.entries()) {
      w.set(BigInt(owner),i+1);
      for (let a=owner; a!==p; a=parent.get(a)) {
        const b=parent.get(a);
        f.write(a,b,rational(raw(f.read(a,b))+1));
      }
    }
  }
  function gate(op,a,b,j=0) {
    const r=f.compare(kernel,op,w,a,b,j);
    assert.equal(raw(r.outward)+raw(r.peer),0);
    assert.equal(raw(r.outward)-raw(r.prior),r.term.changeThirds);
    return r.term;
  }
  function swap(a,b) {
    const t=gate('exchange',a,b);
    assert.equal(t.amplitudeHalves,2);
    return t.changeThirds;
  }
  return {w,f,gate,swap,read:()=>cuts.map(r=>raw(f.enclosed(r))),
          checkpoint:()=>[[...f.seams],[...w]]};
}

const histogram={};
assert.equal(record.trials.length,16);
for (let j=0; j<4; j++) for (let k=0; k<4; k++) {
  const x=record.trials[4*j+k], rig=prepare();
  assert.deepEqual(rig.read(),x.opening);
  const services=[];
  for (const [rank,a,b] of schedule) {
    const slot=(a===1 && b===3) ? j : (a===25 && b===66) ? k : 0;
    const t=rig.gate('repair',a,b,slot);
    if (t.collar!==null) {
      assert.equal(Math.abs(t.amplitudeHalves),1);
      services.push([rank,a,b,t.coin,t.collar,t.left,t.right]);
    } else {
      assert.deepEqual([t.amplitudeHalves,t.changeThirds],[2,0]);
    }
  }
  assert.equal(services.length,2);
  assert.deepEqual(services,x.services);
  assert.deepEqual(rig.read(),x.settled);
  const saved=rig.checkpoint();
  const calibration=cuts.slice(-2).map(([a,b])=>{
    const gain=rig.swap(a,b);
    assert.equal(rig.swap(a,b)+gain,0);
    assert.deepEqual(rig.checkpoint(),saved);
    return gain;
  });
  assert.deepEqual(calibration,x.calibration);
  const shift=rig.swap(1,25);
  assert.equal(shift,x.shift);
  assert.deepEqual(rig.read(),x.compared);
  histogram[shift]=(histogram[shift]??0)+1;
  assert.equal(rig.swap(1,25)+shift,0);
  assert.deepEqual(rig.checkpoint(),saved);
}
assert.deepEqual(histogram,record.histogram);

// Independently count material contributions to C,W,K,J from the local
// stock labels and read the final entry directly on each complete boundary.
function readRegion(rig,region) {
  const stocks=region.map(a=>rig.w.get(BigInt(a)));
  const C=stocks.filter(x=>x>=1 && x<=3).length;
  const W=stocks.filter(x=>x>=4).length+stocks.filter(x=>x===6).length;
  const K=stocks.filter(x=>x===5 || x===6).length;
  return [C,W,K,2*C-3*W,raw(rig.f.enclosed(region))];
}
const difference=(after,before)=>after.map((x,i)=>x-before[i]);
const separate=prepare(), triple=[18,0,16], initial=readRegion(separate,triple);
const moved=[[18,1],[0,3],[16,12]].map(([a,b])=>{
  separate.swap(a,b);
  return [a,b,...difference(readRegion(separate,triple),initial)];
});
assert.deepEqual(moved,record.other_composition.opposite_flows);
const joint=prepare(), region=[...triple,1], before=readRegion(joint,region);
for (const [a,b] of [[16,12],[0,4],[18,28],[28,31],[18,28],[1,3]]) joint.swap(a,b);
assert.deepEqual(difference(readRegion(joint,region),before),record.other_composition.together);
const parent=prepare();
assert.equal(parent.swap(3,1),record.diagnostic.parent);
console.log({schedule:values.archive?'raw archive':'receipt',services:schedule.length,
             trials:record.trials.length,histogram,compositionChecks:4});
