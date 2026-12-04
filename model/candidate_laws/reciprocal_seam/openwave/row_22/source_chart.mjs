// Recover the enrolled and refused contacts around Bernhard's first fractional booking.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [collider, mode] = process.argv.slice(2);
assert(collider && ['--verify', '--deposit'].includes(mode), 'Pass a Collider checkout and --verify or --deposit');
const reader = pathToFileURL(resolve(collider, 'docs/LSS/player-archive-camera.js'));
const {archiveCamera, nativeCameraAddress} = await import(reader);
const {archiveRoot} = await import(new URL('electric-archive.js', reader));
const run = 'level202-r7904';
const digest = bytes => createHash('sha256').update(bytes).digest('hex');
const manifest = readFileSync(new URL('../../runs/level202-r7904/manifest.json', import.meta.url));
const signal = AbortSignal.timeout(120000);
const live = await fetch(new URL(run + '/manifest.json', archiveRoot), {signal});
assert(live.ok);
assert.deepEqual(Buffer.from(await live.arrayBuffer()), manifest);
const signed = JSON.parse(manifest);
assert.equal(signed.run, run);
const cohort = JSON.parse(readFileSync(new URL('../row_12/neutral-reference-cuts.json', import.meta.url)));
assert.equal(cohort.native_manifest_sha256, digest(manifest));
const {neutral_home: home, one_third_donor: donor} = cohort.cases[0];
const colourSource = JSON.parse(readFileSync(new URL('../row_12/winding-colour-readout.json', import.meta.url)));
assert.equal(colourSource.observers.home, home);
assert.equal(colourSource.observers.donor, donor);
const center = await nativeCameraAddress(run, donor, {signal});
const radius = 24;
const materials = new Map();
async function load(url, init) {
  const response = await fetch(url, init);
  if (url.pathname.endsWith('/material/rows.u8')) {
    const range = /^bytes (\d+)-(\d+)\/(\d+)$/.exec(response.headers.get('Content-Range'));
    assert(response.status === 206 && range && Number(range[1]) % 48 === 0);
    const bytes = new Uint8Array(await response.clone().arrayBuffer());
    assert.equal(bytes.length, Number(range[2]) - Number(range[1]) + 1);
    assert.equal(bytes.length % 48, 0);
    materials.set(Number(range[1]) / 48, bytes);
  }
  return response;
}
const camera = await archiveCamera(run, center, {row: donor, radius, signal, load});
assert.equal(camera.clippedOwners, 0);
const rows = camera.cells.map(c => {
  const [offset, bytes] = [...materials].find(([first, page]) =>
    c.archiveRow >= first && c.archiveRow < first + page.length / 48);
  const start = 48 * (c.archiveRow - offset);
  return [c.archiveRow, c.offset, c.ring, Array.from(bytes.subarray(start, start + 4)), c.electric];
}).sort((a,b) => a[0] - b[0]);
const gateways = camera.gateways.map(g => {
  const [a,b] = g.archiveRows;
  assert(a < b);
  return [a,b,g.slot_a,g.slot_b,g.port_a,g.port_b,g.rank,...g.receipts];
}).sort((a,b) => a[0] - b[0] || a[1] - b[1]);
const output = {run, release: signed.release, manifest_sha256: digest(manifest), radius,
  address_base: camera.addressBase, donor, home, stationary: colourSource.observers.stationary, rows, gateways};
const file = new URL('source-chart.json', import.meta.url);
if (mode === '--deposit') writeFileSync(file, JSON.stringify(output)+'\n');
else assert.deepEqual(JSON.parse(readFileSync(file)), output);
console.log(`Matched ${rows.length} core owners and ${gateways.length} reciprocal contacts around donor ${donor}.`);
