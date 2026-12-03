// Independent enrolled-neighbour and sharp-charge replay using direct native rows and the Collider WASM law.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {openSync, closeSync, readSync, readFileSync} from 'node:fs';
import {resolve, join} from 'node:path';
import {pathToFileURL} from 'node:url';

const data = new URL('.', import.meta.url);
const readReceipt = name => JSON.parse(readFileSync(new URL(name, data)));
const hash = bytes => createHash('sha256').update(bytes).digest('hex');
const slice = resolve(process.argv[3] ?? '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904');
const custody = readReceipt('winding-colour-custody.json');
const manifest = readFileSync(join(slice, 'manifest.json'));
assert.equal(hash(manifest), custody.native_manifest_sha256);
const root = join(slice, 'material');
function bytesAt(filename, width, owner) {
  const fd = openSync(join(root, filename), 'r');
  const bytes = Buffer.alloc(width);
  try { assert.equal(readSync(fd, bytes, 0, width, width * owner), width); }
  finally { closeSync(fd); }
  return bytes;
}
const selected = [];
const archived = readReceipt('archived-gate-comparison.json');
const chargeTransfers = archived.cases.filter(c => [c.source_charge_thirds, c.receiver_charge_thirds].sort().join() === '0,1');
assert.equal(chargeTransfers.length, 21);
for (const entry of chargeTransfers) {
  const neutralSource = entry.source_charge_thirds === 0;
  const home = neutralSource ? entry.source : entry.receiver;
  const donor = neutralSource ? entry.receiver : entry.source;
  const record = custody.cases.find(c => c.home === home && c.donor === donor);
  assert.ok(record);
  const rowsAt = n => bytesAt('rows.u8', 48, n);
  const electricAt = n => bytesAt('electric.i8', 8, n);
  const raw = rowsAt(home), electric = electricAt(home);
  const graph = bytesAt('neighbors.u32', 12, home), reverse = bytesAt('reverse.u8', 3, home);
  const passed = [];
  for (let slot = 0; slot < 3; slot++) {
    const peer = graph.readUInt32LE(slot * 4), back = reverse[slot];
    assert.equal(bytesAt('neighbors.u32', 12, peer).readUInt32LE(4 * back), home);
    assert.equal(bytesAt('reverse.u8', 3, peer)[back], slot);
    const other = rowsAt(peer), peerElectric = electricAt(peer);
    if (peer === donor) {
      assert.equal(electric[7], slot);
      assert.equal(peerElectric[7], back);
      assert.deepEqual([electric[5], electric[6], peerElectric[5], peerElectric[6]], [0, 0, 1, 1]);
      for (const [i, change] of [[3,1],[4,0]]) {
        assert.equal(electric.readInt8(i) - electric.readInt8(slot), change);
        assert.equal(peerElectric.readInt8(i) - peerElectric.readInt8(back) + change, 0);
      }
      continue;
    }
    const mutual = Boolean(raw[7] & (1 << slot)) && Boolean(other[7] & (1 << back));
    const single = other[0] === 1 && other[1] === 1 && other[2] === 1;
    const stationary = other[22] !== 1 && other.subarray(37, 40).every(v => v === 255);
    assert.equal(stationary, peerElectric[7] === 128);
    if (mutual && single && stationary && peerElectric[5] === 1 && peerElectric[6] === 1) passed.push(peer);
  }
  assert.deepEqual(passed, record.passing_adjacent_owners);
  for (const spectator of passed) selected.push([home, donor, spectator]);
}
selected.sort((a,b) => a[0] - b[0] || a[2] - b[2]);
assert.equal(selected.length, 13);
assert.deepEqual(selected[0], [48006002,48006004,48006007]);
const [home, donor, spectator] = selected[0];
const homeRow = bytesAt('rows.u8', 48, home), sourceRow = bytesAt('rows.u8', 48, donor), otherRow = bytesAt('rows.u8', 48, spectator);
assert.deepEqual([...homeRow.subarray(22,29)], [1,1,30,8,10,8,10]);
assert.equal(sourceRow[37], 8 + 2*homeRow[31] + homeRow[32]);
assert.equal(homeRow.readUInt16LE(10), sourceRow.readUInt16LE(8));
assert.equal(homeRow.readUInt16LE(8), otherRow.readUInt16LE(12));
assert.deepEqual([homeRow.readUInt16LE(10),homeRow.readUInt16LE(8)], [7,9]);

const lss = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS');
const wasm = readFileSync(join(lss, 'engine/lss.wasm'));
assert.equal(hash(wasm), 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {materialTerms} = await import(pathToFileURL(join(lss, 'electric-field.js')));
let initial = 0, heralded = 0, formedEqual = 0;
for (let here = 1; here <= 5; here++) for (let give = 1; give <= 5; give++) for (let stay = 1; stay <= 5; stay++) {
  initial++;
  if (kernel.electric_charge_thirds(here) !== 0 || kernel.electric_charge_thirds(give) !== 1 || kernel.electric_charge_thirds(stay) !== 1) continue;
  heralded++;
  const [forward] = materialTerms(kernel, 'exchange', here, give);
  const [withheld] = materialTerms(kernel, 'withhold', here, give);
  const [inverse] = materialTerms(kernel, 'exchange', forward.left, forward.right);
  assert.deepEqual([forward.left,forward.right,forward.changeThirds], [give,here,1]);
  assert.deepEqual([withheld.left,withheld.right,withheld.changeThirds], [here,give,0]);
  assert.deepEqual([inverse.left,inverse.right,inverse.changeThirds], [here,give,-1]);
  if (forward.left === stay) formedEqual++;
}
assert.deepEqual([initial, heralded, formedEqual], [125,9,3]);

const measured = readReceipt('winding-colour-readout.json');
const pairedTerm = measured.original_home_contour.ordered_crossings.findIndex(c => c.outer[0] === donor);
assert.notEqual(pairedTerm,-1);
function audit(report) {
  assert.equal(report.native_manifest_sha256, hash(manifest));
  assert.equal(report.custody_receipt_sha256, hash(readFileSync(new URL('winding-colour-custody.json', data))));
  assert.equal(report.perimeter_receipt_sha256, hash(readFileSync(new URL('neutral-reference-cuts.json', data))));
  assert.deepEqual(report.observers, {home, donor, stationary:spectator, booked_mouths_home_donor:[8,10], adjacent_mouths_home_stationary:[2,1]});
  const count = xs => xs.reduce((a,b) => a+b, 0);
  const near = (x,y) => assert.ok(Number.isFinite(x) && Math.abs(x-y) < 2e-8, `${x} vs ${y}`);
  const width = n => Math.sqrt(Math.log(2*12/0.01)/(2*n));
  const compiled = readReceipt('transported-colour-control.json').port_calibration;
  assert.deepEqual(compiled, report.port_calibration);
  const allowance = compiled.conservative_odd_systematic_allowance;
  assert.deepEqual(Object.keys(report.stages),['forward','withheld','inverse','inverse_at_donor']);
  assert.deepEqual(Object.keys(report.controls),['antisymmetric','symmetric']);
  for (const [name, r] of Object.entries({...report.stages, ...report.controls})) {
    const positive = name in report.controls;
    const forward = name === 'forward' || positive;
    const admit = forward || name === 'inverse_at_donor';
    assert.equal(r.offered, 65536);
    const hist = r.incoming_charge_histogram;
    assert.equal(hist.length, positive ? 1 : 27);
    assert.equal(new Set(hist.map(v => v.home_donor_neighbour_thirds.join())).size, hist.length);
    for (const v of hist) assert.ok(Number.isSafeInteger(v.shots) && v.shots >= 0 && v.home_donor_neighbour_thirds.length === 3 && v.home_donor_neighbour_thirds.every(q => [-3,0,1].includes(q)));
    assert.equal(count(hist.map(v => v.shots)), r.offered);
    const success = hist.find(v => v.home_donor_neighbour_thirds.join() === '0,1,1').shots;
    assert.equal(r.incoming_heralded, success);
    assert.equal(r.incoming_refused, r.offered - success);
    const joint = r.joint_record, rows = joint.colour_outcomes_by_common_basis;
    assert.equal(rows.length, 4);
    for (const row of rows) assert.ok(row.length === 9 && row.every(x => Number.isSafeInteger(x) && x >= 0));
    const total = count(rows.flat()), equal = count(rows.map(row => row[0]+row[4]+row[8]));
    assert.equal(total, admit ? success : 0);
    assert.deepEqual([r.colour_admitted,r.equal_clicks,joint.colour_refusals], [total,equal,success-total]);
    assert.equal(joint.outward_thirds_by_ordered_crossing.length, 3);
    assert.equal(joint.facing_thirds_by_ordered_crossing.length, 3);
    for (let i = 0; i < 3; i++) {
      assert.equal(joint.outward_thirds_by_ordered_crossing[i], forward && i === pairedTerm ? 1 : 0);
      assert.equal(joint.outward_thirds_by_ordered_crossing[i] + joint.facing_thirds_by_ordered_crossing[i], 0);
    }
    const opening = success / r.offered;
    near(r.incoming_admission_99[0], Math.max(0,opening - width(r.offered)));
    near(r.incoming_admission_99[1], Math.min(1,opening + width(r.offered)));
    const exactHerald = positive ? 1 : 9/125;
    assert.ok(r.incoming_admission_99[0] <= exactHerald && exactHerald <= r.incoming_admission_99[1]);
    if (!total) {
      assert.equal(r.odd_estimate, null);
      assert.equal(r.odd_99_including_compilation, null);
      continue;
    }
    const weight = 1 - 2*equal/total;
    const predicted = !positive ? 1/3 : name === 'antisymmetric' ? 1 : 0;
    near(weight, r.odd_estimate);
    near(r.odd_99_including_compilation[0], Math.max(0,weight-2*width(total)-allowance));
    near(r.odd_99_including_compilation[1], Math.min(1,weight+2*width(total)+allowance));
    assert.ok(r.odd_99_including_compilation[0] <= predicted && predicted <= r.odd_99_including_compilation[1]);
  }
}
audit(measured);
for (const breakRecord of [
  x => x.stages.forward.joint_record.facing_thirds_by_ordered_crossing[pairedTerm] = 1,
  x => x.stages.withheld.odd_estimate = 0,
  x => x.stages.forward.joint_record.colour_outcomes_by_common_basis[0][0]++,
  x => x.observers.stationary = donor,
]) {
  const damaged = structuredClone(measured);
  breakRecord(damaged);
  assert.throws(() => audit(damaged));
}
console.log('Checked 42 native neighbours, all 125 three-stock inputs in WASM, and each joint winding/colour record and interval. Four corruptions rejected.');
