// Reacquire complete native spheres and the strict contacts inside the Level 202 camera.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {gzipSync, gunzipSync} from 'node:zlib';

const [collider, action] = process.argv.slice(2);
assert(collider && ['--verify', '--deposit'].includes(action), 'Pass the Collider checkout and --verify or --deposit');
const reader = pathToFileURL(resolve(collider, 'docs/LSS/player-archive-camera.js'));
const {archiveCamera} = await import(reader);
const {archiveRoot, release} = await import(new URL('electric-archive.js', reader));
assert.equal(release, '20261203-electric-seams-v1');
const pins = {
  level1: 'af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3',
  level2: '1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594',
  level3: '3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135',
  level4: 'c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6',
  'level202-r7904': 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac',
};
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
async function object(path, digest) {
  const response = await fetch(new URL(path, archiveRoot), {signal: AbortSignal.timeout(60000)});
  assert.equal(response.status, 200);
  const bytes = Buffer.from(await response.arrayBuffer());
  assert.equal(sha(bytes), digest, path);
  return bytes;
}

function readEnd(id, slot, material, electric) {
  return [id, slot, material[4 + slot], material.readUInt16LE(8 + 2 * slot),
    material[0], material[1], electric[5], electric[6], electric[slot]];
}

async function sphere(manifest) {
  const path = name => manifest.run + '/material/' + name;
  const [rows, electric, peers, reverse] = await Promise.all(
    ['rows.u8', 'electric.i8', 'neighbors.u32', 'reverse.u8'].map(name =>
      object(path(name), manifest.files[path(name)].sha256)));
  const owners = manifest.owners;
  assert.deepEqual([rows.length, electric.length, peers.length, reverse.length],
    [48, 8, 12, 3].map(width => width * owners));
  const read = (a, slot) => readEnd(a, slot, rows.subarray(48 * a, 48 * a + 48),
    new Int8Array(electric.buffer, electric.byteOffset + 8 * a, 8));
  const contacts = [];
  for (let a = 0; a < owners; a++) {
    for (let s = 0; s < 3; s++) {
      const b = peers.readUInt32LE(12 * a + 4 * s);
      const t = reverse[3 * a + s];
      assert(b < owners && t < 3 && a !== b);
      assert.equal(peers.readUInt32LE(12 * b + 4 * t), a);
      assert.equal(reverse[3 * b + t], s);
      if (a >= b) continue;
      const left = read(a, s), right = read(b, t);
      assert.equal(left[2] >>> 4, right[2] >>> 4);
      if (left[2] >>> 4 === 1) contacts.push([left, right]);
    }
  }
  return {owners, contacts};
}

async function aperture(manifest) {
  const chart = JSON.parse(readFileSync(new URL('../row_04/phase-aperture.json', import.meta.url)));
  assert.equal(manifest.run, chart.run);
  const pages = [];
  async function load(url, options) {
    const response = await fetch(url, options);
    if (url.pathname.endsWith('/material/rows.u8') && response.status === 206) {
      const first = Number(/^bytes=(\d+)-/.exec(options.headers.Range)[1]);
      assert.equal(first % 48, 0);
      pages.push([first / 48, Buffer.from(await response.clone().arrayBuffer())]);
    }
    return response;
  }
  const camera = await archiveCamera(chart.run, chart.center, {radius: chart.radius, load, signal: AbortSignal.timeout(60000)});
  assert.equal(camera.clippedOwners, 0);
  const cells = new Map(camera.cells.map(c => [c.offset, c]));
  const read = (address, slot) => {
    const cell = cells.get(address);
    const [start, bytes] = pages.find(([s, p]) => cell.archiveRow >= s && 48 * (cell.archiveRow - s) < p.length);
    const index = 48 * (cell.archiveRow - start);
    return readEnd(address, slot, bytes.subarray(index, index + 48), cell.electric);
  };
  const contacts = camera.gateways.filter(g => g.strict).map(g => [read(g.a, g.slot_a), read(g.b, g.slot_b)]);
  contacts.sort(([a], [b]) => a[0] - b[0]);
  return {owners: cells.size, center: chart.center, radius: chart.radius, address_base: camera.addressBase, contacts};
}

const runs = {};
for (const [run, digest] of Object.entries(pins)) {
  const manifest = JSON.parse(await object(run + '/manifest.json', digest));
  assert.equal(manifest.run, run);
  assert.equal(manifest.release, release);
  const readings = run.startsWith('level202') ? await aperture(manifest) : await sphere(manifest);
  runs[run] = {manifest_sha256: digest, seed: manifest.seed, ...readings};
}
const records = {release, endpoint_columns: ['address', 'slot', 'service_word', 'service_rank',
  'initial_load', 'settled_load', 'initial_charge_thirds', 'settled_charge_thirds', 'outward_thirds'], runs};
const file = new URL('contact-readings.json.gz', import.meta.url);
if (action === '--deposit') {
  writeFileSync(file, gzipSync(JSON.stringify(records) + '\n', {level: 9}));
} else {
  assert.deepEqual(records, JSON.parse(gunzipSync(readFileSync(file))));
  console.log('Matched charge, load and reciprocal contacts on four whole spheres and the Level 202 camera.');
}
