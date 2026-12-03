// Run with node natural_rim_face_step.mjs LDC_CHECKOUT R7904_RUN --verify (or --write).
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {closeSync, openSync, readFileSync, readSync, writeFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [ldc, archive, mode] = process.argv.slice(2);
assert.ok(ldc && archive && ['--write', '--verify'].includes(mode));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const run = 'level202-r7904';
const data = join(ldc, 'docs/LSS/data/excitations');
const manifestBytes = readFileSync(join(archive, 'manifest.json'));
const manifest = JSON.parse(manifestBytes);
const rawRim = readFileSync(join(data, run + '-rim-transfer.json'));
const rim = JSON.parse(rawRim);
assert.equal(sha(rawRim), '0abde1f0105b666ac84129a22cdb63b3670795d8cbe5b63c1dca825b03175889');
assert.equal(sha(manifestBytes), rim.native_manifest_sha256);
assert.equal(manifest.run, run);
const src = join(ldc, 'docs/LSS/electric-field.js');
const wasm = readFileSync(join(ldc, 'docs/LSS/engine/lss.wasm'));
const fieldPins = JSON.parse(readFileSync(join(data, run + '-field-response-panel.json')));
assert.equal(sha(readFileSync(src)), fieldPins.field_reader_sha256);
assert.equal(sha(wasm), fieldPins.kernel_sha256);

const {ElectricField, rational, showFraction} = await import(pathToFileURL(resolve(src)));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const route = rim.archive.witnesses.named_lower.booked_routes[2];
const donor = route.row, receiver = route.peer;
const widths = {'neighbors.u32': 12, 'reverse.u8': 3, 'electric.i8': 8, 'rows.u8': 48, 'core-mask.u8': 1};
const files = new Map();
function readRow(name, row) {
  const size = widths[name], bytes = Buffer.alloc(size);
  assert.ok(row >= 0 && row < manifest.owners);
  assert.equal(readSync(files.get(name), bytes, 0, size, row * size), size);
  return bytes;
}
const cycle = [];
try {
  for (const key of Object.keys(widths)) {
    assert.equal(manifest.files[run+'/material/'+key].sha256, rim.native_input_sha256[key]);
    files.set(key, openSync(join(archive, 'material', key), 'r'));
  }
  let row = donor, slot = route.slot;
  do {
    assert.ok(cycle.length < 6 && !cycle.includes(row));
    cycle.push(row);
    const next = readRow('neighbors.u32', row).readUInt32LE(4 * slot);
    const back = readRow('reverse.u8', row)[slot];
    assert.equal(readRow('neighbors.u32', next).readUInt32LE(4 * back), row);
    assert.equal(readRow('reverse.u8', next)[back], slot);
    assert.equal(readRow('core-mask.u8', row)[0], 1);
    assert.equal(readRow('electric.i8', row).readInt8(slot), 0);
    assert.equal(readRow('electric.i8', next).readInt8(back), 0);
    row = next; slot = (back + 1) % 3;
  } while (row !== donor || slot !== route.slot);
  assert.equal(cycle[1], receiver);
  assert.equal(cycle.length, 6);
  for (const [site, charge] of [[donor, 1], [receiver, 0]]) {
    assert.equal(readRow('rows.u8', site)[1], 1);
    assert.equal(readRow('electric.i8', site).readInt8(6), charge);
  }
} finally {
  for (const fd of files.values()) closeSync(fd);
}
const edges = cycle.map((row, i) => [row, cycle[(i+1)%cycle.length]]);
const settings = [];
for (const denominator of [3,6,12]) {
  const h = rational(1,denominator);
  let contrast;
  for (const stock of [1,2,3]) {
    for (const operation of ['withhold','exchange']) {
      const field = new ElectricField(edges,[cycle]);
      const bank = new Map([[BigInt(donor), stock], [BigInt(receiver), 4]]);
      const transfer = field.compare(kernel, operation, bank, donor, receiver, 0);
      const active = operation === 'exchange';
      assert.equal(showFraction(transfer.outward), String(active ? route.outward_thirds : 0));
      assert.equal(showFraction(transfer.peer), String(active ? route.peer_outward_thirds : 0));
      const around = () => edges.map(([a,b]) => showFraction(field.read(a,b)));
      const before = around();
      field.step(h);
      const observed = around();
      const d2 = denominator ** 2;
      // A single face adds -h² times its former signed circulation to each oriented edge.
      const predicted = edges.map((_,i) => showFraction(rational(active ? (i===0 ? 1-d2 : 1) : 0,d2)));
      assert.deepEqual(observed, predicted);
      assert.equal(showFraction(field.enclosed([donor])), active ? '-1' : '0');
      assert.equal(showFraction(field.enclosed([receiver])), active ? '1' : '0');
      for (const other of cycle.slice(2)) assert.equal(showFraction(field.enclosed([other])), '0');
      if (active) contrast = observed;
      field.step(h,true);
      assert.deepEqual(around(),before);
      field.compare(kernel,operation,bank,donor,receiver,0);
      assert.ok(around().every(v => v === '0'));
      assert.equal(bank.get(BigInt(donor)), stock);
      assert.equal(bank.get(BigInt(receiver)), 4);
    }
  }
  settings.push({step:showFraction(h), oriented_face_changes_thirds:contrast});
}
const result = {run, release:manifest.release, native_manifest_sha256:sha(manifestBytes),
  rim_receipt_sha256:sha(rawRim), field_reader_sha256:fieldPins.field_reader_sha256,
  kernel_sha256:fieldPins.kernel_sha256, component_id:rim.archive.witnesses.named_lower.component_id,
  ordered_face_rows:cycle, preparation:'Matched copies on the fully read hexagon incident to the booked exit. The sharp primary electrode changes on all six edges are zero. Enroll only this face and set its initial magnetic field to zero. Replay the registered swap or withhold it, then apply one face step. This continuation is commissioned.',
  unit:'Each oriented electric change is expressed in thirds of e. The net changes quoted below sum the enrolled outgoing edges on the difference chart.',
  after_exchange_before_step_thirds:[-1,0,0,0,0,0], settings,
  receiver_net_change_thirds:1, donor_net_change_thirds:-1, other_net_changes_thirds:0,
  controls:'Withhold gives six zeros. Every eligible incoming colour gives identical readings. Reverse the face step and then the exchange to recover the initial stocks and all six electrodes.',
  inference:'At each tested step the exchange contrast occupies all six edges while the two endpoint divergences stay fixed. A fractional net turn on this apparatus can accompany a circulating field with multiple paths. The absolute starting flux, full-board evolution, binding energy and self-selection of a string are separate premises.'};
const output = new URL('natural-rim-face-step.json',import.meta.url);
if (mode === '--write') writeFileSync(output,JSON.stringify(result,null,2)+'\n');
else assert.deepEqual(JSON.parse(readFileSync(output)),result);
console.log(run,cycle,settings);
