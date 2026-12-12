// Read only published bytes through the Collider. No local archive or new shot.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const expected = JSON.parse(await readFile(new URL('receipt.json', import.meta.url)));
const file = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS/electric-archive.js');
const hash = data => createHash('sha256').update(data).digest('hex');
const reader = hash(await readFile(file));
assert.equal(reader, '4e1ef05b2c2e82996c8117d7f602c611afec21796bda5600a2baf62f549e020d');
const {archiveRoot, observe} = await import(pathToFileURL(file));
const folder = new URL(expected.run + '/', archiveRoot);
const manifest = await fetch(new URL('manifest.json', folder));
assert.equal(manifest.status, 200);
assert.equal(hash(new Uint8Array(await manifest.arrayBuffer())), expected.manifest_sha256);

async function row(name, index, width) {
  const start = index * width;
  const end = start + width - 1;
  const response = await fetch(new URL('material/' + name, folder), {
    headers: {Range: 'bytes=' + start + '-' + end},
  });
  assert.equal(response.status, 206);
  assert(response.headers.get('Content-Range').startsWith('bytes ' + start + '-' + end + '/'));
  const data = Buffer.from(await response.arrayBuffer());
  assert.equal(data.length, width);
  return data;
}

const pairs = [];
for (const pair of expected.earliest_examples) {
  const endpoints = [];
  for (const [k, sample] of pair.entries()) {
    const [home, key, receipt] = await Promise.all([
      observe(expected.run, sample.row), row('keys.u64', sample.row, 8), row('rows.u8', sample.row, 48),
    ]);
    assert.equal(home.release, expected.release);
    assert.equal(home.digest, expected.electric_sha256);
    assert.equal(home.seed, expected.seed);
    assert.equal(home.shot, 0);
    assert(home.core);
    assert.equal(key.readBigUInt64LE(), BigInt(sample.offset));
    assert.equal(receipt[0], sample.load);
    assert.equal(receipt[1], 1);
    const link = home.readings[sample.slot];
    const peer = pair[1 - k];
    assert.equal(receipt[4 + link.slot], 16 + sample.load + 4 * peer.load);
    assert.equal(link.peer, peer.row);
    assert.equal(link.back, peer.slot);
    assert.equal(link.primary, sample.change_thirds);
    assert.equal(home.charge[1] - home.charge[0], link.primary);
    endpoints.push({row: home.index, offset: Number(key.readBigUInt64LE()), load: receipt[0],
      slot: link.slot, peer: link.peer, primary: link.primary, charge: home.charge});
  }
  assert.equal(endpoints[0].primary + endpoints[1].primary, 0);
  pairs.push(endpoints);
}
console.log(JSON.stringify({release: expected.release, run: expected.run,
  manifest_sha256: expected.manifest_sha256, reader_sha256: reader, unit: 'e/3', pairs}, null, 2));
