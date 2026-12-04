// Recover the complete aperture, including refused seams and both orientations of a birth.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [collider, action, halo] = process.argv.slice(2);
assert(collider && ['--verify', '--deposit'].includes(action) && [undefined, '--halo'].includes(halo),
  'Pass the Collider checkout, --verify or --deposit, and optionally --halo');
const reader = pathToFileURL(resolve(collider, 'docs/LSS/player-archive-camera.js'));
const {archiveCamera} = await import(reader);
const {archiveRoot} = await import(new URL('electric-archive.js', reader));
const run = 'level202-r7904';
const manifest = readFileSync(new URL('../../runs/level202-r7904/manifest.json', import.meta.url));
const digest = createHash('sha256').update(manifest).digest('hex');
assert.equal(digest, 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac');
assert.equal(JSON.parse(manifest).run, run);
const published = await fetch(new URL(run + '/manifest.json', archiveRoot), {signal: AbortSignal.timeout(60000)});
assert(published.ok);
assert.deepEqual(Buffer.from(await published.arrayBuffer()), manifest);
const center = 1557806886;
const radius = halo ? 26 : 24;
const camera = await archiveCamera(run, center, {radius, signal: AbortSignal.timeout(60000)});
assert.equal(camera.run, run);
assert.equal(camera.center, center);
assert.equal(camera.clippedOwners, 0);
const sites = camera.cells.map(c => [c.offset, c.ring]).sort((a, b) => a[0] - b[0]);
const gateways = camera.gateways.map(g => {
  assert(g.a < g.b);
  assert.equal(g.strict, (g.receipts[0] >> 4) === 1);
  return [g.a, g.b, g.rank, ...g.receipts, g.outward];
}).sort((a, b) => a[0] - b[0] || a[1] - b[1]);
let records = {run, center, radius, manifest_sha256: digest, sites, gateways};
const file = new URL(halo ? 'persistence-halo.json' : 'phase-aperture.json', import.meta.url);
if (halo) {
  const raw = readFileSync(new URL('phase-aperture.json', import.meta.url));
  const inner = JSON.parse(raw);
  const present = new Set(sites.filter(([, ring]) => ring <= inner.radius).map(([p]) => p));
  const inside = ([a, b]) => present.has(a) && present.has(b);
  assert.deepEqual({...records, radius: inner.radius, sites: sites.filter(([p]) => present.has(p)),
    gateways: gateways.filter(inside)}, inner);
  const slots = camera.gateways.filter(g => g.rank !== null)
    .sort((a, b) => a.a - b.a || a.b - b.b).map(g => [g.slot_a, g.slot_b]);
  records = {...records, inner_sha256: createHash('sha256').update(raw).digest('hex'),
    sites: sites.filter(([p]) => !present.has(p)), gateways: gateways.filter(edge => !inside(edge)),
    enrolled_slots: slots};
}
if (action === '--deposit') {
  writeFileSync(file, JSON.stringify(records) + '\n');
} else {
  assert.deepEqual(records, JSON.parse(readFileSync(file)));
  console.log(`Matched ${sites.length} owners and ${gateways.length} reciprocal gateway records.`);
}
