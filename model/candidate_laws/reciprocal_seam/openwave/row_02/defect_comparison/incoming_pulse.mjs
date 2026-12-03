// Compare a prepared transverse field signal at the two branches of one ordinary repair.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const run = 'level202-r3000';
const release = '20261203-electric-seams-v1';
const assets = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS');
const archive = process.argv[3] ??
  `/Volumes/My Passport/OPH Universes/Reciprocal Seam/${release}/observations`;
const manifest = readFileSync(resolve(archive, run, 'manifest.json'));
const camera = readFileSync(resolve(assets, 'data/player-electric/face.json'));
const wasm = readFileSync(resolve(assets, 'engine/lss.wasm'));
const sha256 = bytes => createHash('sha256').update(bytes).digest('hex');
const manifestSha = '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47';
assert.equal(sha256(manifest), manifestSha);
assert.equal(sha256(camera), 'b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4');
assert.equal(sha256(wasm), 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const packet = JSON.parse(camera);
assert.equal(JSON.parse(manifest).release, release);
assert.equal(packet.release, release);
assert.equal(packet.run, run);

const targetFace = [1597173417, 1597173419, 1597173416, 1597173460, 1597173463, 1597173462];
const launchFace = [1597173419, 1597173418, 1597173429, 1597173431, 1597173428, 1597173416];
const [target, receiver] = targetFace;
const partner = 1597173422;
const support = [1597173410, 1597173411, 1597173408];
const reference = [target, partner, ...support];
const referenceEdges = reference.slice(1).map((owner, i) => [reference[i], owner]);
const ring = face => face.map((owner, i) => [owner, face[(i + 1) % face.length]]);
const seamKey = ([x, y]) => x < y ? `${x}:${y}` : `${y}:${x}`;
const targetEdges = ring(targetFace);
const launchEdges = ring(launchFace);
const shared = targetEdges.filter(edge => launchEdges.some(other => seamKey(edge) === seamKey(other)));
assert.deepEqual(shared, [[1597173419, 1597173416]]);
const edges = [...new Map(
  [...targetEdges, ...launchEdges, ...referenceEdges].map(edge => [seamKey(edge), edge])
).values()];
const rows = new Map(packet.nodes.map(row => [row[0], row]));
for (const [owner, peer] of edges) {
  const row = rows.get(owner), back = rows.get(peer);
  const slot = row[4].indexOf(peer);
  const peerSlot = row[5][slot], word = row[6][slot];
  assert(slot >= 0 && word >> 4 !== 3);
  assert.equal(back[4][peerSlot], owner);
  assert.equal(back[5][peerSlot], slot);
  assert.equal(back[6][peerSlot], (word & 240) | ((word & 3) << 2) | ((word >> 2) & 3));
  assert.equal(back[7][peerSlot], row[7][slot]);
  assert.equal(back[8][peerSlot] + row[8][slot], 0);
}
const sourceRow = rows.get(target), sourceSlot = sourceRow[4].indexOf(partner);
assert.equal(sourceRow[6][sourceSlot] >> 4, 1);
assert.equal(sourceRow[7][sourceSlot], 20);
assert.equal(sourceRow[8][sourceSlot], -3);

const { ElectricField, materialTerms, rational, showFraction } =
  await import(pathToFileURL(resolve(assets, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const birthTerms = materialTerms(kernel, 'repair', 0, 6);
const charge = [0, 1, 1, 1, 0, -3, -3];
const faces = [targetFace, launchFace];
const chargeBudget = ({ field, stocks }) => {
  for (const [address, stock] of stocks)
    assert.equal(showFraction(field.enclosed([address])), String(charge[stock]));
};
function prepare(stock, circulation, coin) {
  const field = new ElectricField(edges, faces, referenceEdges.map(([x, y], i) =>
    [x, y, rational([0, -3, -2, -1][i])]));
  const stocks = new Map(edges.flat().map(address => [BigInt(address), 0]));
  stocks.set(BigInt(partner), 6);
  support.forEach((address, i) => stocks.set(BigInt(address), i + 1));
  chargeBudget({ field, stocks });
  const branch = birthTerms.findIndex(term => term.coin === coin && term.left === stock);
  const write = field.compare(kernel, 'repair', stocks, target, partner, branch);
  assert.equal(Math.abs(write.term.amplitudeHalves), 1);
  for (const [x, y] of launchEdges) {
    assert.equal(showFraction(field.read(x, y)), '0');
    field.write(x, y, rational(circulation));
  }
  chargeBudget({ field, stocks });
  return { field, stocks };
}

const words = field => [
  ...edges.map(edge => field.read(...edge)),
  ...faces.map(face => field.faces.get(face.join(',')).magnetic)
];
const subtract = (a, b) => rational(a.n * b.d - b.n * a.d, a.d * b.d);
const edgeAtTarget = edges.findIndex(edge => seamKey(edge) === seamKey([target, receiver]));
const signs = [-1, 1];
const ticks = 12;
const banksByCoin = [];
for (const coin of [0, 1]) {
  const charged = [0, ...signs].map(sign => prepare(5, sign, coin));
  const neutral = [0, ...signs].map(sign => prepare(4, sign, coin));
  const signals = signs.map(circulation => ({ circulation, fieldComparisons: 0 }));
  let quietContacts = 0;
  for (let tick = 1; tick <= ticks; tick++) {
    for (const bank of [...charged, ...neutral]) {
      for (const [x, y] of edges) {
        const contact = bank.field.compare(kernel, 'repair', bank.stocks, x, y, 0);
        assert.equal(contact.term.amplitudeHalves, 2);
        assert.equal(contact.term.changeThirds, 0);
        assert.deepEqual([contact.term.left, contact.term.right], contact.before);
        quietContacts++;
      }
      bank.field.step(rational(1, 3));
      chargeBudget(bank);
    }
    for (const [i, signal] of signals.entries()) {
      const chargedOff = words(charged[0].field), chargedOn = words(charged[i + 1].field);
      const neutralOff = words(neutral[0].field), neutralOn = words(neutral[i + 1].field);
      const response = chargedOn.map((word, j) => subtract(word, chargedOff[j]));
      assert.deepEqual(response, neutralOn.map((word, j) => subtract(word, neutralOff[j])));
      signal.fieldComparisons += response.length;
      const atSeam = response[edgeAtTarget], atFace = response[edges.length];
      if (!signal.firstTargetResponse && atSeam.n !== 0n && atFace.n !== 0n) {
        signal.firstTargetResponse = {
          tick, electricThirds: showFraction(atSeam), magneticThirds: showFraction(atFace)
        };
      }
    }
  }
  assert(signals.every(signal => signal.firstTargetResponse));
  for (const bank of charged) assert.equal(bank.stocks.get(BigInt(target)), 5);
  for (const bank of neutral) assert.equal(bank.stocks.get(BigInt(target)), 4);
  const control = charged[0];
  const wordsBefore = words(control.field);
  const stocksBefore = [...control.stocks];
  assert.equal(control.stocks.get(BigInt(receiver)), 0);
  const booked = control.field.compare(kernel, 'exchange', control.stocks, target, receiver, 0);
  chargeBudget(control);
  assert.deepEqual([booked.term.left, booked.term.right, booked.term.changeThirds], [0, 5, 3]);
  control.field.compare(kernel, 'exchange', control.stocks, target, receiver, 0);
  chargeBudget(control);
  assert.deepEqual(words(control.field), wordsBefore);
  assert.deepEqual([...control.stocks], stocksBefore);
  banksByCoin.push({ coin, quietContacts, signals,
    bookedTransferControl: { receiverStock: 5, seamFluxChangeThirds: 3, inverseRestored: true } });
}

console.log(JSON.stringify({
  release, run, manifestSha, targetFace, launchFace, target, partner, receiver, ticks, banksByCoin
}, null, 2));
