// Replay the compiled birth, exchanges and quiet comparisons around the commissioned stage.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { closeSync, openSync, readFileSync, readSync, statSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const assets = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS');
const release = '20261203-electric-seams-v1';
const run = 'level202-r3000';
const archive = process.argv[3] ??
  `/Volumes/My Passport/OPH Universes/Reciprocal Seam/${release}/observations`;
const receipt = JSON.parse(readFileSync(new URL('staged-echo.json', import.meta.url)));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const manifestBytes = readFileSync(resolve(archive, run, 'manifest.json'));
assert.equal(sha(manifestBytes), '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47');
assert.equal(receipt.manifestSha, sha(manifestBytes));
assert.deepEqual([receipt.run, receipt.release], [run, release]);
const manifest = JSON.parse(manifestBytes);
assert.equal(manifest.release, release);

const camera = readFileSync(resolve(assets, 'data/player-electric/face.json'));
const wasm = readFileSync(resolve(assets, 'engine/lss.wasm'));
assert.equal(sha(camera), 'b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4');
assert.equal(sha(wasm), 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const packet = JSON.parse(camera);
assert.deepEqual([packet.run, packet.release], [run, release]);
const rows = new Map(packet.nodes.map(row => [row[0], row]));
const { ElectricField, materialTerms, rational, showFraction } =
  await import(pathToFileURL(resolve(assets, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;

const [home, peer] = receipt.tagApertures;
const { heldPartner, rim, references, clock } = receipt;
assert.deepEqual([home, peer, heldPartner], [1597149965, 1597149962, 1597149967]);
assert.equal(rim[0], peer);
assert.equal(references[0], home);
const links = chain => chain.slice(1).map((b, i) => [chain[i], b]);
const rimEdges = links([...rim, rim[0]]);
const clockEdges = links([...clock, clock[0]]);
const referenceEdges = links(references);
const matterEdges = [...rimEdges, ...referenceEdges, [home, peer], [home, heldPartner]];
const owners = [...new Set(matterEdges.flat())];
assert.equal(clock.some(address => owners.includes(address)), false);

const verified = JSON.parse(readFileSync(resolve(archive, '..', 'verification.json'))).files;
const records = new Map();
for (const [name, width] of [
  ['keys.u64', 8], ['rows.u8', 48], ['core-mask.u8', 1],
  ['neighbors.u32', 12], ['electric.i8', 8],
]) {
  const key = `${run}/material/${name}`;
  const file = resolve(archive, key);
  const { bytes, sha256 } = manifest.files[key];
  assert.deepEqual(verified[key], { bytes, sha256 });
  assert.equal(statSync(file).size, bytes);
  const fd = openSync(file, 'r');
  try {
    for (const address of [...owners, ...clock]) {
      const row = rows.get(address);
      assert(row, 'Missing camera owner');
      const buf = Buffer.alloc(width);
      assert.equal(readSync(fd, buf, 0, width, row[2] * width), width);
      if (!records.has(address)) records.set(address, {});
      records.get(address)[name] = buf;
    }
  } finally {
    closeSync(fd);
  }
}

for (const [address, raw] of records) {
  assert.equal(raw['keys.u64'].readBigUInt64LE(), BigInt(address));
  assert.equal(raw['core-mask.u8'][0], 1);
}
function gateway(a, b) {
  const left = rows.get(a), right = rows.get(b);
  const i = left[4].indexOf(b), j = right[4].indexOf(a);
  assert(i >= 0 && j >= 0);
  const word = left[6][i];
  assert([0, 1].includes(word >> 4));
  assert.equal(right[6][j], (word & 240) | ((word & 3) << 2) | ((word >> 2) & 3));
  assert.equal(left[5][i], j);
  assert.equal(right[5][j], i);
  for (const [start, end, slot] of [[left, right, i], [right, left, j]]) {
    const raw = records.get(start[0]);
    assert.equal(raw['rows.u8'][4 + slot], start[6][slot]);
    assert.equal(raw['rows.u8'].readUInt16LE(8 + 2 * slot), start[7][slot]);
    assert.equal(raw['neighbors.u32'].readUInt32LE(4 * slot), end[2]);
    assert.equal(raw['electric.i8'].readInt8(slot), start[8][slot]);
  }
  assert.equal(left[7][i], right[7][j]);
  assert.equal(left[8][i] + right[8][j], 0);
  return [word, left[7][i], left[8][i]];
}
for (const edge of [...matterEdges, ...clockEdges]) gateway(...edge);
// The route-local clock uses a second face through the parked observer.
// Its six owners are in the archived set above. Verify each new adjacency.
const parkedClockFace = [home, 1597149957, 1597149959, 1597149958, 1597149964, heldPartner];
for (const edge of links([...parkedClockFace, home])) gateway(...edge);
assert.deepEqual(gateway(home, peer), [1, 2, 0]);
assert.deepEqual(gateway(home, heldPartner), [18, 1, 0]);

const charge = [0, 1, 1, 1, 0, -3, -3];
const birth = materialTerms(kernel, 'repair', 6, 0);
assert.equal(birth.length, 4);
// All three types of service in the stationary phase hold are quiet in both
// sharp alternatives. A phase in their native coefficients would enter the fringe.
for (const [atHome, atPeer] of [[5, 0], [0, 5]]) {
  for (const [left, right] of [[atHome, 4], [atPeer, 0], [atHome, atPeer]]) {
    const terms = materialTerms(kernel, 'repair', left, right);
    assert.equal(terms.length, 1);
    const [term] = terms;
    assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.changeThirds, term.collar],
                     [left, right, 2, 0, null]);
  }
}
const magnetic = (field, face) => field.faces.get(face.join(',')).magnetic;
const word = (field, probe, face) => [...probe.map(edge => field.read(...edge)), magnetic(field, face)]
  .map(showFraction);
assert.equal(receipt.panels.length, 8);
let swaps = 0, quiet = 0;
for (const panel of receipt.panels) {
  const branch = birth.findIndex(term => term.coin === panel.formationCoin && term.left === 5 && term.right === 4);
  assert(branch >= 0);
  assert.deepEqual([birth[branch].amplitudeHalves, birth[branch].changeThirds], [-1, 0]);
  assert.deepEqual(panel.arms.map(arm => arm.stagedCoin), [0, 1]);
  for (const [index, arm] of panel.arms.entries()) {
    const initial = referenceEdges.map((edge, i) => [...edge, rational(i - 3)]);
    const field = new ElectricField(matterEdges, [rim], initial);
    const stocks = new Map(owners.map(address => [BigInt(address), 0]));
    stocks.set(BigInt(home), 6);
    references.slice(1).forEach((address, i) => stocks.set(BigInt(address), i + 1));
    const checkGauss = () => {
      for (const [address, stock] of stocks) {
        assert.equal(showFraction(field.enclosed([address])), String(charge[stock]));
      }
    };
    checkGauss();
    field.compare(kernel, 'repair', stocks, home, heldPartner, branch);
    checkGauss();
    // Python establishes the coherent staging columns and their adjoint. Here
    // replay each separate sharp input to the native controls with its Gauss dressing.
    const moving = index === 0;
    const flux = moving ? '3' : '0';
    if (moving) {
      stocks.set(BigInt(home), 0);
      stocks.set(BigInt(peer), 5);
      field.write(home, peer, rational(3));
    }
    assert.equal(arm.chargedAperture, moving ? peer : home);
    assert.equal(arm.stagedLinkThirds, flux);
    checkGauss();
    const stocksBefore = [...stocks];
    const meter = new ElectricField(clockEdges, [clock], clockEdges.map(edge => [...edge, rational(1)]));
    assert.deepEqual(word(meter, [clockEdges[0]], clock), arm.clockBefore);
    let position = 0;
    const schedule = [...Array(panel.dwell).fill(0), ...panel.calendar];
    for (const hops of schedule) {
      for (let i = 0; i < Math.abs(hops); i++) {
        const next = (position + Math.sign(hops) + rim.length) % rim.length;
        const { before, term } = field.compare(kernel, 'exchange', stocks, rim[position], rim[next], 0);
        assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.collar], [before[1], before[0], 2, null]);
        checkGauss();
        position = next;
        swaps++;
      }
      for (const [a, b] of [[home, heldPartner], rimEdges[position]]) {
        const { before, term, prior, outward } = field.compare(kernel, 'repair', stocks, a, b, 0);
        assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.collar], [...before, 2, null]);
        assert.deepEqual(outward, prior);
        quiet++;
      }
      field.step();
      meter.step();
      checkGauss();
    }
    assert.equal(position, 0);
    assert.deepEqual([...stocks], stocksBefore);
    assert.equal(showFraction(field.read(home, peer)), flux);
    assert.equal(showFraction(field.read(home, heldPartner)), '0');
    assert.deepEqual(referenceEdges.map(edge => showFraction(field.read(...edge))), ['-3', '-2', '-1']);
    assert.deepEqual(word(field, rimEdges, rim), arm.rimAndMagneticThirds);
    assert.deepEqual(word(meter, [clockEdges[0]], clock), arm.clockAfter);
    assert.equal(panel.referenceElapsed[index], schedule.length);
  }
}
console.log(`Verified ${records.size} archived owners, 16 sharp staged paths, ${swaps} compiled exchanges and ${quiet} quiet contacts. Terminal stocks, fields and clock words agree. Coherent staging and adjoint are commissioned in the Python reader.`);
