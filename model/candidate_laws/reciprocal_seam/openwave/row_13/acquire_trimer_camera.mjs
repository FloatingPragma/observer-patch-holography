// Project retained stocks, primary service and booked custody from the published release.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {gzipSync, gunzipSync} from 'node:zlib';

const [collider, mode] = process.argv.slice(2);
assert(collider && ['--verify', '--deposit'].includes(mode), 'Pass a Collider checkout and --verify or --deposit');
const reader = pathToFileURL(resolve(collider, 'docs/LSS/player-archive-camera.js'));
const {archiveCamera, nativeCameraAddress} = await import(reader);
const {archiveRoot} = await import(new URL('electric-archive.js', reader));
const run = 'level202-r7904';
const manifest = readFileSync(new URL('../../runs/level202-r7904/manifest.json', import.meta.url));
const manifestHash = createHash('sha256').update(manifest).digest('hex');
const source = JSON.parse(readFileSync(new URL('../row_12/neutral-reference-cuts.json', import.meta.url)));
assert.equal(source.native_manifest_sha256, manifestHash);
const donor = source.cases[0].one_third_donor;
const signal = AbortSignal.timeout(120000);
const live = await fetch(new URL(run+'/manifest.json', archiveRoot), {signal});
assert(live.ok);
assert.deepEqual(Buffer.from(await live.arrayBuffer()), manifest);
const center = await nativeCameraAddress(run, donor, {signal});
const radius = 24;
const pages = [];
async function load(url, init) {
  const res = await fetch(url, init);
  if (url.pathname.endsWith('/material/rows.u8')) {
    const m = /^bytes (\d+)-(\d+)\/(\d+)$/.exec(res.headers.get('Content-Range'));
    assert(res.status === 206 && m && Number(m[1])%48 === 0);
    const bytes = new Uint8Array(await res.clone().arrayBuffer());
    assert.equal(bytes.length, Number(m[2])-Number(m[1])+1);
    pages.push([Number(m[1])/48, bytes]);
  }
  return res;
}
const camera = await archiveCamera(run, center, {row:donor, radius, signal, load});
assert.equal(camera.clippedOwners, 0);
const rows = new Map(camera.cells.map(c=>[c.offset,c.archiveRow]));
const data = camera.cells.sort((a,b)=>a.archiveRow-b.archiveRow).map(c=>{
  const [offset, bytes] = pages.find(([first, page])=>c.archiveRow>=first && c.archiveRow<first+page.length/48);
  const start = 48*(c.archiveRow-offset);
  const peers = c.neighbors.map(p=>rows.get(p.offset)??null);
  const words = c.neighbors.map(p=>p.service_receipt);
  const [,, ,forward,back,q,settled,slot] = c.electric;
  const current = slot<0 ? null : forward - c.electric[slot];
  if (slot>=0) assert.equal(back, c.electric[slot]);
  return [c.archiveRow,c.offset,c.ring,...bytes.slice(start,start+4),q,settled,slot,current,peers,words];
});
const raw = Buffer.from(JSON.stringify({run,manifest_sha256:manifestHash,donor,radius,rows:data})+'\n');
const file = new URL('trimer-camera.json.gz', import.meta.url);
if (mode === '--deposit') writeFileSync(file, gzipSync(raw,{level:9}));
else assert.deepEqual(gunzipSync(readFileSync(file)), raw);
console.log('Matched '+data.length+' original material, custody and electric rows.');
