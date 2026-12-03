// Recover the named weak-Z terminals and their local charts from the deposited native rows.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [collider, action] = process.argv.slice(2);
assert(collider && ['--verify', '--deposit'].includes(action), 'Pass a Collider checkout and --verify or --deposit');
const reader = pathToFileURL(resolve(collider, 'docs/LSS/player-archive-camera.js'));
const {archiveCamera} = await import(reader);
const {archiveRoot} = await import(new URL('electric-archive.js', reader));
const digest = bytes => createHash('sha256').update(bytes).digest('hex');
const radius = 12;

async function materialRow(run, index) {
  const start = index * 48;
  const end = start + 47;
  const response = await fetch(new URL(run + '/material/rows.u8', archiveRoot), {
    headers: {Range: 'bytes=' + start + '-' + end}, signal: AbortSignal.timeout(60000)
  });
  assert.equal(response.status, 206);
  assert(response.headers.get('Content-Range')?.startsWith('bytes ' + start + '-' + end + '/'));
  const bytes = new Uint8Array(await response.arrayBuffer());
  assert.equal(bytes.length, 48);
  return Array.from(bytes);
}

const cases = [];
for (const run of ['level202-r2582', 'level202-r3000', 'level202-r7904']) {
  const file = new URL('../flux_settling_20261203/excitation_catalogue/' + run + '.json', import.meta.url);
  const bytes = readFileSync(file);
  const catalogue = JSON.parse(bytes);
  const manifest = await fetch(new URL(run + '/manifest.json', archiveRoot), {signal: AbortSignal.timeout(60000)});
  assert(manifest.ok);
  assert.equal(digest(new Uint8Array(await manifest.arrayBuffer())), catalogue.native_manifest_sha256);
  for (const tag of ['lower_z', 'upper_z']) {
    const specimen = catalogue.weak_branches[tag].representative;
    const camera = await archiveCamera(run, specimen.station, {
      radius, row: specimen.row_index, partner: specimen.partner, signal: AbortSignal.timeout(90000)
    });
    const terminals = [];
    for (const [member, index] of [['station', 'row_index'], ['partner', 'partner_row'], ['receiver', 'receiver_row']]) {
      const cell = camera.cells.find(c => c.address === specimen[member]);
      assert.equal(cell?.archiveRow, specimen[index]);
      terminals.push({offset: cell.offset, archive_row: cell.archiveRow, electric: cell.electric,
                      material: await materialRow(run, cell.archiveRow)});
    }
    const sites = camera.cells.map(c => [c.offset, c.ring]).sort((a,b) => a[0]-b[0]);
    const gateways = camera.gateways.map(g => [g.a, g.b, g.rank, ...g.receipts, g.outward])
      .sort((a,b) => a[0]-b[0] || a[1]-b[1]);
    const links = [terminals[1], terminals[2]].map(t => {
      const link = camera.gateways.find(g => g.a === Math.min(camera.center, t.offset)
                                            && g.b === Math.max(camera.center, t.offset));
      assert(link);
      return [link.slot_a, link.slot_b];
    });
    cases.push({run, tag, catalogue_sha256: digest(bytes), radius, clipped: camera.clippedOwners,
                terminals, links, sites, gateways});
  }
}
const file = new URL('catalogue-phase-inputs.json', import.meta.url);
if (action === '--deposit') {
  writeFileSync(file, JSON.stringify(cases) + '\n');
} else {
  assert.deepEqual(cases, JSON.parse(readFileSync(file)));
}
console.log('Verified six catalogue leads against the three public archives.');
