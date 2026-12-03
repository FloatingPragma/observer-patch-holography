import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {archiveCamera} from '../../../../../../large-defect-collider/docs/LSS/player-archive-camera.js';
import {materialTerms} from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

// Fixed sites along the certified supplier route, with the number of links
// from the central observer. These are neither elapsed times nor distances.
const anchors = [[1557806886, 4050], [1559173894, 5800], [1545808051, 7105]];
const radius = 8;
const wasm = readFileSync(new URL('../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm', import.meta.url));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const hash = bytes => createHash('sha256').update(bytes).digest('hex');
const run = 'level202-r7904';
const manifest = readFileSync(new URL('../../runs/level202-r7904/manifest.json', import.meta.url));
const manifestDigest = hash(manifest);
assert.equal(manifestDigest, 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac');

// For verification during publication, keep discovery metadata pinned to the
// local copy. Every geometry, load and electric row still comes from actual
// public byte ranges and is checked by the normal camera decoder.
function load(url, options) {
  if (process.argv.includes('--local-manifest')) {
    if (url.pathname.endsWith('/supplementary.json')) return new Response(JSON.stringify({
      schema:'oph.reciprocal-seam.observations.supplementary.v1', release:'20261203-electric-seams-v1',
      runs:{[run]:{manifest:run+'/manifest.json', manifest_sha256:manifestDigest, owners:96012001}}
    }));
    if (url.pathname.endsWith('/'+run+'/manifest.json')) return new Response(manifest);
  }
  return fetch(url, options);
}

function readAperture(camera) {
  assert.equal(camera.clippedOwners, 0, 'Every site in the chosen aperture must report.');
  const cells = new Map(camera.cells.map(c => [c.offset, c]));
  let births=0, later=0, laterVacancies=0, outside=0;
  let example;
  for (const gate of camera.gateways.filter(g => g.strict)) {
    assert.deepEqual(gate.receipts.map(word => word & 3).sort(), [0,2]);
    const ends = [cells.get(gate.a), cells.get(gate.b)];
    assert.deepEqual(ends.map(c => c.electric[6]).sort((a,b)=>a-b), [-3,0]);
    const neutral = ends.find(c => c.electric[6] === 0);
    births++;
    for (const slot of neutral.neighbors) {
      if (!slot.enrolled || slot.service_rank <= gate.rank) continue;
      assert.equal(slot.service_receipt >> 4, 0);
      assert.equal(slot.service_receipt & 3, 1);
      assert.equal(neutral.electric[slot.slot], 0);
      if (!slot.verified) { outside++; continue; }
      const receiver = cells.get(slot.offset);
      const peer = receiver.neighbors[slot.reverse_slot];
      assert.equal(peer.service_rank, slot.service_rank);
      assert.equal(receiver.electric[peer.slot], 0);
      later++;
      if ((peer.service_receipt & 3) !== 0) continue;
      laterVacancies++;
      example ??= {neutral:neutral.offset, receiver:receiver.offset, birthRank:gate.rank,
        receiverRank:slot.service_rank, neutralSlot:slot.slot, receiverSlot:peer.slot,
        receiverSettledCharge:receiver.electric[6], nativeReceiptWords:[slot.service_receipt,peer.service_receipt]};
    }
  }
  return {center:camera.center, owners:camera.cells.length, pairedGateways:camera.gateways.length,
    births, laterPairedQuiet:later, laterOutsideAperture:outside, laterQuietToVacancy:laterVacancies,
    ...(example ? {example} : {})};
}

const apertures=await Promise.all(anchors.map(async ([address, routeHandoffs]) => {
  const timeout = () => AbortSignal.timeout(45000);
  await assert.rejects(archiveCamera('level202-r3000',address,{load,radius,signal:timeout()}),
    /no calibrated core record/);
  const camera=await archiveCamera(run,address,{load,radius,signal:timeout()});
  return {routeHandoffs,...readAperture(camera)};
}));
assert.ok(apertures.every(p=>p.births>0));
assert.ok(apertures.some(p=>p.laterPairedQuiet>0));
// The fixture calls the same receiving pointer on matched fresh copies after
// replacing the quiet intervention with a booked exchange on the witnessed edge.
const controls=Object.fromEntries(['repair','exchange'].map(operation=>{
  const [term]=materialTerms(kernel,operation,4,0);
  const strict=materialTerms(kernel,'repair',term.right,6)
    .filter(branch=>branch.collar!==null).reduce((sum,branch)=>sum+branch.amplitudeHalves**2/4,0);
  return [operation,{receivedStock:term.right,currentThirds:term.changeThirds,doubleProbeStrictProbability:strict}];
}));
assert.deepEqual(controls,{repair:{receivedStock:0,currentThirds:0,doubleProbeStrictProbability:1},
  exchange:{receivedStock:4,currentThirds:0,doubleProbeStrictProbability:0}});
const result={run,manifestDigest,kernelSHA256:hash(wasm),apertureRadius:radius,apertures,controls};
if(process.argv.includes('--verify')) {
  assert.deepEqual(result,JSON.parse(readFileSync(new URL('r7904-receivers.json',import.meta.url))));
  console.log('Verified the three larger-shard apertures and both native receiver controls.');
} else {
  console.log(JSON.stringify(result,null,2));
}
