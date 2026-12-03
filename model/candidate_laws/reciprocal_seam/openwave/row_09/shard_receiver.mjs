import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {decodeCamera} from '../../../../../../large-defect-collider/docs/LSS/player-camera.js';
import {readRow9Shard, runRow9Shard} from '../../../../../../large-defect-collider/docs/LSS/row-09-shard.js';

const ldc = new URL('../../../../../../large-defect-collider/docs/LSS/',import.meta.url);
const bytes = readFileSync(new URL('data/player-electric/row9.json',ldc));
const digest = createHash('sha256').update(bytes).digest('hex');
const manifest = JSON.parse(readFileSync(new URL('data/player-electric/manifest.json',ldc)));
assert.equal(digest,'c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be');
assert.equal(digest,manifest.cameras.row9.sha256);
const packet = JSON.parse(bytes), source = manifest.sources[packet.run];
assert.equal(packet.run,'level202-r3000');
assert.equal(packet.material_sha256,source.native_input_sha256['rows.u8']);
const wasm = readFileSync(new URL('engine/lss.wasm',ldc));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const camera = decodeCamera(packet);
const result = {run:packet.run, release:packet.release, camera_sha256:digest,
  material_sha256:packet.material_sha256,electric_sha256:source.native_input_sha256['electric.i8'],
  read:readRow9Shard(kernel,camera)};
const r = result.read;
assert.equal(r.births,r.neutralAtDonor+r.neutralAtPartner);
assert.equal(r.births,r.noBooking+r.samePartner+r.outside+Object.values(r.third).reduce((a,b)=>a+b,0));
assert.equal(r.named.received,5);
assert.equal(r.named.receiverBefore,4);
assert.ok(r.named.receiverRank < r.named.birthRank);
assert.equal(r.matched.arms.exchange.receiverCode,4);
assert.equal(r.matched.arms.repair.receiverCode,0);
assert.deepEqual(r.probeStrictProbability,{neutral:0,vacancy:1,charged:0});
assert.equal(runRow9Shard(kernel,{camera}).length,6);
// These distortions preserve the named wiring and the terminal inventory.
// They change the paired sharp record required by this reader.
const donor = camera.cells.find(c=>c.offset===1569394661);
donor.electric[6]=0;
assert.throws(()=>readRow9Shard(kernel,camera),/Sharp birth/);
donor.electric[6]=-3;
donor.electric[3]=0;
assert.throws(()=>readRow9Shard(kernel,camera),/WASM exchange/);
if (process.argv.includes('--verify')) {
  assert.deepEqual(result,JSON.parse(readFileSync(new URL('./shard-receiver.json',import.meta.url))));
  console.log('Verified six playback stages, all birth and booking comparisons, weights and two corrupted-read controls.');
} else {
  console.log(JSON.stringify(result,null,2));
}
