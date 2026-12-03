// Follow both terms of the final-law birth into an archived settled vacancy.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { closeSync, openSync, readFileSync, readSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const assets = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS');
const { ElectricField, materialTerms, rational, showFraction } =
  await import(pathToFileURL(resolve(assets, 'electric-field.js')));
const read = name => readFileSync(resolve(assets, name));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const manifestSha = '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47';
const release = '20261203-electric-seams-v1';
const run = 'level202-r3000';
const camera = read('data/player-electric/face.json');
const wasm = read('engine/lss.wasm');
assert.equal(sha(camera), 'b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4');
assert.equal(sha(wasm), 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const packet = JSON.parse(camera);
assert.equal(packet.release, release);
assert.equal(packet.run, run);
const rows = new Map(packet.nodes.map(row => [row[0], row]));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const owners = [1597173417, 1597173422, 1597173410, 1597173457, 1597173468, 1597173462];
const [partner, source, relay, receiver] = owners;
const seams = owners.slice(1).map((peer, i) => [owners[i], peer]);
const program = [[source, relay], [relay, receiver], [source, relay]];

function gateway(a, b) {
  const left = rows.get(a), right = rows.get(b);
  const i = left[4].indexOf(b), j = right[4].indexOf(a);
  assert(i >= 0 && j >= 0, 'A comparison must use a camera gateway');
  const word = left[6][i];
  assert([0, 1].includes(word >> 4), 'A comparison needs both endpoints enrolled');
  assert.equal(left[5][i], j);
  assert.equal(right[5][j], i);
  assert.equal(right[6][j], (word & 240) | ((word & 3) << 2) | ((word >> 2) & 3));
  assert.equal(left[7][i], right[7][j]);
  assert.equal(left[8][i] + right[8][j], 0);
  return { rank: left[7][i], strict: word >> 4 === 1, flux: left[8][i] };
}

for (const [a, b] of seams) gateway(a, b);
assert.deepEqual(gateway(partner, source), { rank: 20, strict: true, flux: -3 });
assert.deepEqual(gateway(source, relay), { rank: 19, strict: false, flux: 0 });
assert.deepEqual(gateway(relay, receiver), { rank: 28, strict: false, flux: 0 });
// Every receiver service was quiet and read own load zero. No exterior slot is missing.
for (const peer of rows.get(receiver)[4]) gateway(receiver, peer);
assert.deepEqual(rows.get(receiver)[6], [4, 4, 4]);
assert.deepEqual(rows.get(receiver)[7], [31, 11, 28]);

// Optionally verify the receiver's terminal row directly on the external archive.
if (process.argv[3]) {
  const archive = resolve(process.argv[3], run);
  const manifest = readFileSync(resolve(archive, 'manifest.json'));
  assert.equal(sha(manifest), manifestSha);
  const material = resolve(archive, 'material');
  function readRecord(name, width, index) {
    const fd = openSync(resolve(material, name), 'r');
    try {
      const bytes = Buffer.alloc(width);
      assert.equal(readSync(fd, bytes, 0, width, index * width), width);
      return bytes;
    } finally {
      closeSync(fd);
    }
  }
  for (const [address, expected] of [[receiver, [0, 0]], [relay, [1, 1]], [source, [2, 1]], [partner, [0, 1]]]) {
    const row = rows.get(address);
    const archiveIndex = row[2];
    assert.equal(readRecord('keys.u64', 8, archiveIndex).readBigUInt64LE(), BigInt(address));
    assert.equal(readRecord('core-mask.u8', 1, archiveIndex)[0], 1);
    assert.deepEqual([...readRecord('rows.u8', 48, archiveIndex).subarray(0, 2)], expected);
  }
  console.log('Checked the settled receiver vacancy against manifest ' + manifestSha);
}

const charge = [0, 1, 1, 1, 0, -3, -3];
const birthTerms = materialTerms(kernel, 'repair', 0, 6);
assert.equal(birthTerms.length, 4);
for (const [branch, term] of birthTerms.entries()) {
  // Fresh balanced field preparation. The two colour references are held throughout.
  const preparation = [0, -3, -2, -2, -1].map((flux, i) => [...seams[i], rational(flux)]);
  const field = new ElectricField(seams, [], preparation);
  const initial = [0, 6, 1, 0, 1, 1];
  const stocks = new Map(owners.map((owner, i) => [BigInt(owner), initial[i]]));
  const record = () => ({
    stocks: [...stocks.values()],
    flux: seams.map(seam => showFraction(field.read(...seam)))
  });
  const checkGauss = () => {
    for (const [owner, stock] of stocks)
      assert.equal(showFraction(field.enclosed([owner])), String(charge[stock]));
  };
  checkGauss();
  field.compare(kernel, 'repair', stocks, partner, source, branch);
  checkGauss();
  const start = record();
  for (let stroke = 0; stroke < 2; stroke++) {
    for (const seam of program) {
      const exchange = field.compare(kernel, 'exchange', stocks, ...seam, 0);
      assert.equal(exchange.term.amplitudeHalves, 2);
      checkGauss();
    }
    if (stroke === 0) {
      const result = record();
      assert.deepEqual(result.stocks, [term.left, 0, 1, term.right, 1, 1]);
      const neutral = term.right === 4;
      assert.deepEqual(start.flux, neutral ? ['-3', '-3', '-2', '-2', '-1'] : ['0', '-3', '-2', '-2', '-1']);
      assert.deepEqual(result.flux, neutral ? start.flux : ['0', '0', '1', '-2', '-1']);
      console.log(`Coin ${term.coin}, ${neutral ? 'neutral unchanged' : 'charged changed'}: ${start.flux} → ${result.flux}`);
    }
  }
  assert.deepEqual(record(), start);
}
console.log('Both reverse transfers restored every stock and seam flux reading.');
