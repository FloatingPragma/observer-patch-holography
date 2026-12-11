// Replay reciprocal custody and both electric directions on two enrolled Level 202 cuts.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { parseArgs } from 'node:util';

const { values } = parseArgs({ options: { ldc: { type: 'string' }, write: { type: 'boolean' } } });
const local = path => new URL(path, import.meta.url);
const root = resolve(values.ldc ?? fileURLToPath(local('../../../../../../../large-defect-collider/')));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const read = path => JSON.parse(readFileSync(local(path)));
const ringSource = '../complete_code_circuit/observations.json';
const gateSource = '../../row_02/charged_recoil_grating/closed-enrollment.json';
const rings = read(ringSource), enrollment = read(gateSource);
assert.equal(enrollment.manifest_sha256, rings.manifest_sha256);
const pins = read('../closed_components/native-columns.json');
const wasm = readFileSync(resolve(root, 'docs/LSS/engine/lss.wasm'));
const reader = resolve(root, 'docs/LSS/electric-field.js');
assert.equal(sha(wasm), pins.wasm_sha256);
assert.equal(sha(readFileSync(reader)), pins.reader_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const { materialTerms } = await import(pathToFileURL(reader));
const gates = enrollment.oriented_gates_owner_peer_slots_rank_receipts_flux;
const receipt = {
  release: rings.release, manifest_sha256: rings.manifest_sha256,
  enrolled_gates_sha256: sha(readFileSync(local(gateSource))),
  wasm_sha256: sha(wasm), reader_sha256: sha(readFileSync(reader)),
  protocol_sha256: sha(readFileSync(local('PROTOCOL.md'))),
  native_rings: [],
};

function term(operation, left, right) {
  const terms = materialTerms(kernel, operation, left, right);
  assert.equal(terms.length, 1);
  const t = terms[0];
  assert.equal(t.amplitudeHalves, 2);
  assert.equal(t.collar, null);
  return t;
}

function* permutations(source) {
  if (source.length === 0) { yield []; return; }
  for (const a of source) {
    for (const rest of permutations(source.filter(b => b !== a))) yield [a, ...rest];
  }
}

function transfer(word, direction) {
  // Physical indices and electrode signs are fixed for both preparations.
  const blanks = Array(5).fill(0);
  const stock = direction === 1 ? [...word, ...blanks] : [...blanks, ...word];
  const end = direction === 1 ? [...blanks, ...word] : [...word, ...blanks];
  const pulses = Array(5);
  let exchanges = 0;
  for (let k = 0; k < 5; ++k) {
    const start = direction === 1 ? 4-k : 5+k;
    for (let step = 0; step < 5; ++step) {
      const from = start + step*direction, to = from + direction;
      const left = Math.min(from,to), right = Math.max(from,to);
      const tag = stock[from];
      assert.notEqual(tag, 0);
      assert.equal(stock[to], 0);
      const a = stock[left], b = stock[right];
      const t = term('exchange', a, b);
      const s = term('exchange', b, a); // Opposite local ordering at the facing electrode.
      assert.deepEqual([t.left, t.right, s.left, s.right], [b, a, a, b]);
      assert.equal(t.changeThirds + s.changeThirds, 0);
      if (left === 4) {
        assert.equal(pulses[tag - 1], undefined);
        pulses[tag - 1] = s.changeThirds;
      }
      stock[left] = t.left;
      stock[right] = t.right;
      exchanges++;
    }
  }
  assert.deepEqual(stock, end);
  assert.equal(exchanges, 25);
  return pulses;
}

for (const ring of rings.rings) {
  assert.equal(new Set(ring).size, 10);
  for (let k = 0; k < 9; ++k) {
    const a = ring[k], b = ring[k+1];
    assert.ok(gates.some(([i,j,,,rank,leftReceipts,rightReceipts]) =>
      i === a && j === b && rank > 0 && leftReceipts > 0 && rightReceipts > 0));
  }
  const pulseByDirection = {};
  const exterior = {};
  let traces = 0;
  for (const direction of [-1,1]) {
    for (const word of permutations([1,2,3,4,5])) {
      const pulses = transfer(word, direction);
      if (direction in pulseByDirection) assert.deepEqual(pulses, pulseByDirection[direction]);
      else pulseByDirection[direction] = pulses;
      exterior[direction] = pulses.reduce((sum,x) => sum + x, 0);
      traces++;
    }
  }
  const withheld = [1,2,3,4,5].map(b => {
    const t = term('withhold', 0, b);
    assert.deepEqual([t.left, t.right], [0,b]);
    return t.changeThirds;
  });
  assert.deepEqual(withheld, [0,0,0,0,0]);
  receipt.native_rings.push({
    path: ring, cut: [ring[4],ring[5]], material_words_per_direction: 120,
    transfer_traces: traces, exchanges_per_trace: 25, pulses_thirds: pulseByDirection,
    exterior_transfer_thirds: exterior, withhold_thirds: withheld,
  });
}
const output = local('transfers.json');
if (values.write) writeFileSync(output, JSON.stringify(receipt,null,2)+'\n');
else assert.deepEqual(receipt, JSON.parse(readFileSync(output)));
console.log(JSON.stringify(receipt.native_rings.map(r => ({ cut: r.cut, pulses: r.pulses_thirds }))));
