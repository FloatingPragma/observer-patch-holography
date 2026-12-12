// Opt-in local replay through the Collider catalogue's own directory and decoder.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {closeSync, openSync, readFileSync, readSync, statSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [collider, archive] = process.argv.slice(2);
if (!collider || !archive) throw Error('Pass the Collider checkout and the observations directory');
const lss = resolve(collider, 'docs/LSS');
const file = join(lss, 'observer-record-reader.js');
const sha = path => createHash('sha256').update(readFileSync(path)).digest('hex');
const decoder = sha(file);
assert.equal(decoder, '624793a1f4954cfba333dc1a6e5f259ffa1e508392c0205f85ac224b7cf949d5');
const {reader} = await import(pathToFileURL(file));
const {archiveRoot} = await import(pathToFileURL(join(lss,'electric-archive.js')));
const parent = JSON.parse(readFileSync(new URL('../record.json', import.meta.url)));
for (const [run, digest] of Object.entries(parent.manifests))
  assert.equal(sha(join(archive, run, 'manifest.json')), digest);

function slice(path, start, size) {
  assert(size > 0 && size <= 2 ** 21);
  const bytes = Buffer.alloc(size), fd = openSync(path, 'r');
  try { assert.equal(readSync(fd, bytes, 0, size, start), size); }
  finally { closeSync(fd); }
  return bytes;
}
const directory = await reader(async (url, options) => {
  if (url.protocol === 'file:') return new Response(readFileSync(url));
  assert(url.href.startsWith(archiveRoot.href));
  const path = join(archive, url.href.slice(archiveRoot.href.length));
  if (path.endsWith('.json')) return new Response(readFileSync(path));
  const [, a, b] = /^bytes=(\d+)-(\d+)$/.exec(options.headers.Range);
  return new Response(slice(path, +a, +b - a + 1), {status: 206, headers: {
    'Content-Range': 'bytes ' + a + '-' + b + '/' + statSync(path).size
  }});
});
const selected = [];
const short = join(archive, 'level202-r3000/material');
for (const [i, id] of parent.sites.entries()) {
  const p = await directory.lookup(String(id));
  const index = [11084122, 11084127, 11084115, 11083794][i];
  assert.equal(Number(slice(join(short,'keys.u64'),8*index,8).readBigUInt64LE()), id);
  assert.equal(slice(join(short,'core-mask.u8'),index,1)[0],1);
  for (const [name, native] of [['rows.u8',p.raw.material],['electric.i8',p.raw.electric]])
    assert.deepEqual(slice(join(short,name),index*native.length,native.length),Buffer.from(native));
  selected.push({id, rows:[index,p.row], material:Buffer.from(p.raw.material).toString('hex'),
    electric:Buffer.from(p.raw.electric).toString('hex'), status:p.material.status,
    contact:p.booking ? p.gateway[p.booking.slot].offset : null,
    clicks:p.material.clockClicks ?? null, exposure:p.material.exposure ?? null});
}
console.log(JSON.stringify({release:parent.release, manifests:parent.manifests,
  decoder, directory:sha(join(lss,'data/observer-directory/index.json')), selected}, null, 2));
