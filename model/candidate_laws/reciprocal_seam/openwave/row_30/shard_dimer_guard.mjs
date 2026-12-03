// Optional --material checks the selected rows independently against the native binary slice.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {closeSync,openSync,readFileSync,readSync} from 'node:fs';
import {join} from 'node:path';
import {decodeCamera} from '../../../../../../large-defect-collider/docs/LSS/player-camera.js';
import {measureRow30Shard,runRow30Shard} from '../../../../../../large-defect-collider/docs/LSS/row-30-shard.js';

const ldc = new URL('../../../../../../large-defect-collider/docs/LSS/', import.meta.url);
const cameraBytes = readFileSync(new URL('data/player-electric/face.json',ldc));
const manifest = JSON.parse(readFileSync(new URL('data/player-electric/manifest.json',ldc)));
const digest = bytes=>createHash('sha256').update(bytes).digest('hex');
assert.equal(digest(cameraBytes),manifest.cameras.face.sha256);
const packet = JSON.parse(cameraBytes);
assert.equal(packet.run,'level202-r3000');
const inputHashes = manifest.sources[packet.run].native_input_sha256;
assert.equal(packet.material_sha256,inputHashes['rows.u8']);
const wasm = readFileSync(new URL('engine/lss.wasm',ldc));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const camera = decodeCamera(packet);
const panel = measureRow30Shard(kernel,camera);
assert.equal(runRow30Shard(kernel,{camera}).length,6);

// Independent table for this ternary pointer. Check each sharp orientation
// on each service, including the third outcome and the separate total load.
const l={leftDouble:4,rightDouble:0,outside:0,amountTwo:4};
const r={leftDouble:0,rightDouble:4,outside:0,amountTwo:4};
const out={leftDouble:0,rightDouble:0,outside:4,amountTwo:4};
assert.deepEqual(panel.fresh,[{operation:'withhold',fromLeft:l,fromRight:r},
  {operation:'exchange',fromLeft:r,fromRight:l},{operation:'repair',fromLeft:out,fromRight:out}]);
assert.deepEqual(panel.collars,[[2],[-2]]);
assert.deepEqual(panel.collarTransfer.map(s=>s.sourceRank),[10,20]);
for (const source of panel.collarTransfer) {
  // A unit circulation on every edge changes B by -2 after one h=1/3
  // update on the six-edge face. With h=0 the magnetic pulse stays zero.
  assert.deepEqual(source.reads.map(r=>r.lag),[0,1,4]);
  assert.equal(source.reads[1].pulseMinusBaselineMagnetic,'-2');
  assert.equal(source.reads[1].pulseMinusBaselineElectric,'1/3');
  for (const r of source.reads) {
    assert.deepEqual(r.collarReadback,[2,-2]);
    assert.equal(r.receiverElectric[0],r.receiverElectric[1]);
    assert.equal(r.faceMagnetic[0],r.faceMagnetic[1]);
    assert.equal(r.curlOffPulseMinusBaselineMagnetic,'0');
  }
}

function verifyMaterial(folder) {
  const widths = {'rows.u8':48,'keys.u64':8,'neighbors.u32':12,'ports.u8':3,
    'reverse.u8':3,'core-mask.u8':1,'electric.i8':8};
  const files = new Map();
  function sample(name,i) {
    const bytes=Buffer.alloc(widths[name]);
    assert.equal(readSync(files.get(name),bytes,0,bytes.length,i*bytes.length),bytes.length);
    return bytes;
  }
  try {
    for (const name of Object.keys(widths)) files.set(name,openSync(join(folder,name),'r'));
    const indices = new Map(packet.nodes.map(row=>[row[0],row[2]]));
    const strictIds = new Set();
    let fullyWitnessedEndpointCount = 0;
    for (const [offset,,id,ports,peers,backs,words,ranks,electric] of packet.nodes) {
      const data = sample('rows.u8',id), adjacent = sample('neighbors.u32',id);
      assert.equal(sample('keys.u64',id).readBigUInt64LE(),BigInt(offset));
      assert.equal(sample('core-mask.u8',id)[0],1);
      assert.deepEqual([...sample('ports.u8',id)],ports);
      assert.deepEqual([...sample('reverse.u8',id)],backs);
      assert.deepEqual([...new Int8Array(sample('electric.i8',id))],electric);
      const enrolled=[];
      for (let s=0;s<3;s++) {
        if (peers[s]!==null) assert.equal(adjacent.readUInt32LE(4*s),indices.get(peers[s]));
        assert.equal(data[4+s],words[s]);
        assert.equal(data.readUInt16LE(8+2*s),ranks[s]);
        if ((data[4+s]>>4)!==3) enrolled.push(s);
      }
      const birth = enrolled.find(s=>(data[4+s]>>4)===1);
      if (birth===undefined || enrolled.some(s=>peers[s]===null)) continue;
      // The raw post-service load directly checks the single even if this
      // endpoint has no later contact within the run's native calendar.
      assert.equal(data[1],1);
      assert.equal(data[0],data[4+birth]&3);
      for (const s of enrolled.filter(s=>ranks[s]>ranks[birth])) assert.equal(data[4+s]&3,1);
      strictIds.add(id);
    }
    for (const edge of camera.gateways.filter(e=>e.strict)) {
      if (edge.archiveRows.every(id=>strictIds.has(id))) fullyWitnessedEndpointCount+=2;
    }
    assert.equal(fullyWitnessedEndpointCount,2*panel.completeBirths);
    console.log(`Checked ${packet.nodes.length} camera rows against seven native binary files; ${fullyWitnessedEndpointCount} post-service birth endpoints read one.`);
  } finally {
    for (const file of files.values()) closeSync(file);
  }
}
const raw = process.argv.indexOf('--material');
if (raw>=0) verifyMaterial(process.argv[raw+1]);
const report={run:packet.run,release:packet.release,cameraSha256:digest(cameraBytes),
  inputMaterialSha256:packet.material_sha256,inputElectricSha256:inputHashes['electric.i8'],
  wasmSha256:digest(wasm),source:'LDC native archive records and fresh, exact two-rail controls',...panel};
const product=JSON.stringify(report,null,2)+'\n';
if (process.argv.includes('--verify')) {
  assert.equal(product,readFileSync(new URL('shard-dimer-guard.json',import.meta.url),'utf8'));
  console.log(`Verified ${panel.completeBirths} complete births, ${panel.laterEndpointReads} later endpoint reads and six preparation controls.`);
} else process.stdout.write(product);
