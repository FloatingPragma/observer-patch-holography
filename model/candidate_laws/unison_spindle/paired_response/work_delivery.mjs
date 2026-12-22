// The standard receiver presupposes a split by raw sign. Use public Collider
// packet, flood, version and seal operations. Python checks the new split.
import {readFileSync} from 'node:fs';
import {resolve, join} from 'node:path';
import {pathToFileURL} from 'node:url';
import {strict as assert} from 'node:assert';
import {verifyReturns} from './reaction/verify.mjs';

const root = resolve(process.argv[3]);
const load = name => import(pathToFileURL(resolve(process.argv[2], name)));
const {loadRecord} = await load('tools/arc.mjs');
const {packets, receive} = await load('docs/kernel/deliver.js');
const {verify} = await load('docs/kernel/sphere.js');
const {seamChart} = await load('docs/kernel/memory.js');
const {Versions, checkSeal} = await load('docs/kernel/versions.js');
const {sha256Hex, hex} = await load('docs/kernel/sha256.js');

for (const [key, row] of Object.entries(JSON.parse(readFileSync(join(root, 'manifest.json'))))) {
  const {log, codes, tape, book} = loadRecord(join(root, 'records', key));
  if (['reaction','transfer'].includes(process.argv[4])) verifyReturns(log, codes, key);
  else verify(log, codes);
  const local = packets(log, codes, tape, book);
  const n = local.length, T = log.passes;
  const replay = new Versions(log, log.stop_flags[0], {hand: book.hand}, seamChart(log.faces).slots);
  const current = new Uint8Array(3*n);
  for (let t = 0; t < T; t++) {
    for (const p of local) current.set(p.codes.subarray(3*t, 3*t+3), 3*p.home);
    const column = name => {
      const data = tape[name].data, size = data.length/T;
      return data.subarray(t*size, (t+1)*size);
    };
    replay.repair(current, column('lo'), column('hi'), column('rate'), column('close'), log.stop_flags[t+1], 4);
  }
  assert.deepEqual(replay.root, book.active_root);
  const digest = sha256Hex(replay.root);
  assert.deepEqual(row.receipts.map(r => r.receiver), [0, n-1]);
  for (const r of row.receipts) {
    const who = r.receiver;
    const {inbox, routes} = receive(log, local, who);
    assert.deepEqual([...inbox].sort((a,b) => a.home-b.home), local);
    const end = T + routes.at(-1)[1];
    const home = data => data.subarray(32*who, 32*(who+1));
    checkSeal(routes, T, who, home(replay.root), digest, book.hand[end*n+who], home(book.local_root));
    assert.equal(book.seal[who], end+1);
    assert.deepEqual(r, {receiver: who, first: 0, last_repair: T, last_receipt: end,
      seal: end+1, active_sha256: digest, local_sha256: hex(book.local_root, 32*who, 32)});
  }
  console.log(key, digest);
}
