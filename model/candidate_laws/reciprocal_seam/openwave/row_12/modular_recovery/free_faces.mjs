// Compare a completed material winding with an idle copy, then read the source-free magnetic step.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {closeSync, openSync, readFileSync, readSync, writeFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options:{archive:{type:'string'},ldc:{type:'string'},write:{type:'boolean'}}});
assert.ok(values.archive, 'Specify the mounted level202-r7904 directory with --archive');
const local = path => new URL(path,import.meta.url);
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const read = path => JSON.parse(readFileSync(path));
const enrolled = read(local('../../row_02/charged_recoil_grating/closed-enrollment.json'));
const source = read(local('../complete_code_circuit/observations.json'));
const manifestBytes = readFileSync(join(values.archive,'manifest.json'));
assert.equal(sha(manifestBytes), source.manifest_sha256);
assert.equal(enrolled.manifest_sha256, source.manifest_sha256);
const manifest = JSON.parse(manifestBytes);
const root = resolve(values.ldc ?? fileURLToPath(local('../../../../../../../large-defect-collider')));
const wasm = readFileSync(join(root,'docs/LSS/engine/lss.wasm'));
const reader = join(root,'docs/LSS/electric-field.js');
const pins = read(local('../closed_components/native-columns.json'));
assert.equal(sha(wasm),pins.wasm_sha256);
assert.equal(sha(readFileSync(reader)),pins.reader_sha256);
const {ElectricField,rational,showFraction} = await import(pathToFileURL(reader));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const sub = (a,b) => rational(a.n*b.d-b.n*a.d,a.d*b.d);
const cycle = word => word.map((a,i) => [a,word[(i+1)%word.length]]);
const edgeKey = (a,b) => [Math.min(a,b),Math.max(a,b)].join(',');
const sizes = {'keys.u64':8,'neighbors.u32':12,'reverse.u8':3,'core-mask.u8':1,'rows.u8':48,'electric.i8':8};
const files = new Map(), cache = new Map();
function record(name,row) {
  const key = name+':'+row;
  if (!cache.has(key)) {
    assert.ok(row>=0 && row<manifest.owners);
    const width = sizes[name], buf = Buffer.alloc(width);
    assert.equal(readSync(files.get(name),buf,0,width,row*width),width);
    cache.set(key,buf);
  }
  return cache.get(key);
}
const owner = row => Number(record('keys.u64',row).readBigUInt64LE());
const peer = (row,s) => record('neighbors.u32',row).readUInt32LE(4*s);
function walk(row,slot) {
  const first = row, initial = slot, names = [], pairs = [];
  do {
    assert.ok(names.length<6);
    const next=peer(row,slot), back=record('reverse.u8',row)[slot];
    assert.equal(peer(next,back),row);
    assert.equal(record('reverse.u8',next)[back],slot);
    names.push(owner(row));
    pairs.push([row,slot,next,back]);
    row=next;
    slot=(back+1)%3;
  } while (row!==first || slot!==initial);
  assert.equal(new Set(names).size,names.length);
  return {names,pairs};
}
function chart(ring) {
  const id = new Map(enrolled.participant_rows.map(i => [owner(i),i]));
  const along = new Set(cycle(ring).map(([a,b]) => a+','+b));
  const faces = new Map(), edges = new Map();
  for (const [a,b] of cycle(ring)) {
    for (const [u,v] of [[a,b],[b,a]]) {
      const from = id.get(u), to = id.get(v);
      const slots = [0,1,2].filter(i => peer(from,i)===to);
      assert.equal(slots.length,1);
      const {names,pairs} = walk(from,slots[0]);
      const overlap = cycle(names).reduce((sum,[x,y]) =>
        sum+Number(along.has(x+','+y))-Number(along.has(y+','+x)),0);
      if (Math.abs(overlap)!==5) continue;
      assert.equal(overlap,-5);
      assert.equal(names.length,6); // Each fully enrolled hexagon has registered area one.
      const first=names.indexOf(Math.min(...names));
      const ordered=names.slice(first).concat(names.slice(0,first));
      faces.set(ordered.join(','),ordered);
      for (const [i,s,j,t] of pairs) {
        assert.ok(record('core-mask.u8',i)[0] && record('core-mask.u8',j)[0]);
        const l=record('rows.u8',i), r=record('rows.u8',j);
        assert.ok(l[7]&(1<<s) && r[7]&(1<<t));
        assert.ok(l.readUInt16LE(8+2*s)>0);
        assert.equal(l.readUInt16LE(8+2*s),r.readUInt16LE(8+2*t));
        const f=record('electric.i8',i).readInt8(s), g=record('electric.i8',j).readInt8(t);
        assert.ok(f!==-128 && g!==-128);
        assert.equal(f+g,0);
        const x=owner(i), y=owner(j), key=edgeKey(x,y);
        edges.set(key,x<y?[x,y,f]:[y,x,-f || 0]);
      }
    }
  }
  assert.equal(faces.size,2);
  assert.equal(edges.size,11);
  return {faces:[...faces.values()],initial:[...edges.values()]};
}

function experiment(ring, geometry, label, word, direction) {
  const {faces,initial}=geometry;
  const setup = () => new ElectricField(initial.map(([a,b])=>[a,b]),faces,
                                        initial.map(([a,b,f])=>[a,b,rational(f)]));
  const tracking=setup(), idle=setup();
  const starting=new Map(ring.map((a,i)=>[BigInt(a),word[i]??0]));
  const activeStock=new Map(starting), idleStock=new Map(starting);
  let hole=9;
  for (let i=0;i<90;i++) {
    const prev=(hole-direction+10)%10;
    const left=direction===1?prev:hole, right=(left+1)%10;
    const a=ring[left], b=ring[right];
    tracking.compare(kernel,'exchange',activeStock,a,b,0);
    idle.compare(kernel,'withhold',idleStock,a,b,0);
    hole=prev;
  }
  assert.deepEqual(activeStock,starting);
  assert.deepEqual(idleStock,starting);
  const difference = (a,b) => sub(tracking.read(a,b),idle.read(a,b));
  const snapshot = () => ({
    electric:initial.map(([a,b])=>showFraction(difference(a,b))),
    magnetic:faces.map(f=>showFraction(sub(tracking.faces.get(f.join(',')).magnetic,
                                         idle.faces.get(f.join(',')).magnetic))),
  });
  const before=snapshot();
  const ringPulses=cycle(ring).map(([a,b])=>showFraction(difference(a,b)));
  assert.equal(new Set(ringPulses).size,1);
  assert.deepEqual(before.magnetic,['0','0']);
  assert.ok(ring.every(a=>showFraction(sub(tracking.enclosed([a]),idle.enclosed([a])))==='0'));
  const d=BigInt(ringPulses[0]);
  tracking.step(); idle.step(); // h = 1/3; the first two face readings use no exterior face information.
  const after=snapshot();
  const expected=showFraction(rational(5n*d,3n));
  assert.deepEqual(after.magnetic,[expected,expected]);
  assert.ok(ring.every(a=>showFraction(sub(tracking.enclosed([a]),idle.enclosed([a])))==='0'));
  tracking.step(rational(1,3),true); idle.step(rational(1,3),true);
  assert.deepEqual(snapshot(),before);
  return {source:label,direction,common_ring_residual_thirds:ringPulses[0],
          first_free_magnetic_contrast:after.magnetic};
}

const results=[];
try {
  for (const n of Object.keys(sizes)) files.set(n,openSync(join(values.archive,'material',n),'r'));
  for (const ring of source.rings) {
    const geometry=chart(ring), arms=[];
    for (const [label,word] of [['complete word',[1,2,3,4,5]],['lower weak',[5]],
                                ['upper weak',[4]],['one colour',[1]]]) {
      for (const direction of [1,-1]) arms.push(experiment(ring,geometry,label,word,direction));
    }
    results.push({ring,fully_enrolled_hexagons:geometry.faces,arms});
  }
} finally {
  for (const fd of files.values()) closeSync(fd);
}
const receipt={release:manifest.release,manifest_sha256:sha(manifestBytes),wasm_sha256:sha(wasm),
  field_reader_sha256:sha(readFileSync(reader)),chart_electric_unit:'raw thirds of the weak unit',
  field_step:'1/3',booked_exchanges_or_withholds:90,rings:results};
const out=local('free-faces.json');
if(values.write) writeFileSync(out,JSON.stringify(receipt,null,2)+'\n');
else assert.deepEqual(receipt,read(out));
console.log(JSON.stringify(results[0].arms));
