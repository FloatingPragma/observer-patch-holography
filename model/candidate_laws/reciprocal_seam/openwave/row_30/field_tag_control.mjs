// Can an exterior field wave distinguish a neutral weak daughter from vacancy?
// Run with the electric Large Defect Collider checked out alongside RER.
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {ElectricField, materialTerms, rational, showFraction}
  from '../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const wasm = new URL('../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm', import.meta.url);
const kernel = (await WebAssembly.instantiate(await readFile(wasm))).instance.exports;
assert.equal(kernel.electric_abi_version(), 1);
const archive = JSON.parse(await readFile(new URL('../row_01/closed_cut/results.json', import.meta.url))).archive;
assert.equal(archive.run_digest, '7b0cb2fbf44bc06bb86ce64ee9fb8cf8f8695e40c7859d21940c919c6df0f1ac');
const face = [1597173416, 1597173419, 1597173417, 1597173462, 1597173463, 1597173460];
const donor = face[4], target = face[3], remote = [face[1], face[2]], thirdRef = 1597173461;
const edges = face.map((a, i) => [a, face[(i + 1) % face.length]]);
edges.push([donor, thirdRef]);
for (const [a, b] of edges) {
  const links = archive.native_rows[a][3];
  const slot = links.findIndex(link => link[0] === b);
  assert.ok(slot >= 0 && links[slot][5]);
  const reciprocal = archive.native_rows[b][3][links[slot][1]];
  assert.equal(reciprocal[0], a);
  assert.equal(reciprocal[1], slot);
  assert.equal(reciprocal[5], true);
}
assert.equal(archive.native_rows[donor][0], 2);
assert.equal(archive.native_rows[target][0], 0);
const birthLink = archive.native_rows[donor][3].find(link => link[0] === target);
assert.equal(birthLink[2] >> 4, 1);
assert.equal(birthLink[3] >> 4, 1);
assert.equal(birthLink[4], 10);

function prepare(arm) {
  const initial = [[face[5], donor, rational(2)], [thirdRef, donor, rational(1)],
                   [face[0], face[5], rational(1)]];
  const field = new ElectricField(edges, [face], initial);
  const stocks = new Map([...face, thirdRef].map(a => [BigInt(a), 0]));
  for (const [index, a] of [face[0], face[5], thirdRef].entries()) stocks.set(BigInt(a), index + 1);
  const input = arm === 'vacancy' ? 5 : 6;
  stocks.set(BigInt(donor), input);
  const daughter = {vacancy: 0, neutral: 4, charged: 5}[arm];
  const terms = materialTerms(kernel, 'repair', input, 0);
  const branch = terms.findIndex(term => term.right === daughter);
  assert.ok(branch >= 0);
  // Both possible strict collar coins give the same comparison in this sharp arm.
  const matching = terms.filter(term => term.right === daughter);
  assert.equal(matching.length, arm === 'vacancy' ? 1 : 2);
  assert.ok(matching.every(term => term.left === matching[0].left &&
                                  term.changeThirds === matching[0].changeThirds));
  field.compare(kernel, 'repair', stocks, donor, target, branch);
  assert.equal(stocks.get(BigInt(target)), daughter);
  return {field, stocks, daughter};
}

const arms = Object.fromEntries(['vacancy', 'neutral', 'charged'].map(arm => [arm, prepare(arm)]));
function difference(a, b) { return rational(a.n * b.d - b.n * a.d, a.d * b.d); }
const history = [];
for (let step = 0; step <= 6; step++) {
  for (const {field, stocks, daughter} of Object.values(arms)) {
    for (const [stockId, stock] of stocks) {
      assert.deepEqual(field.enclosed([stockId]), rational(kernel.electric_charge_thirds(stock)));
    }
    assert.equal(stocks.get(BigInt(target)), daughter);
    for (const a of remote) assert.equal(stocks.get(BigInt(a)), 0);
  }
  for (const [a, b] of edges) assert.deepEqual(arms.neutral.field.read(a, b), arms.vacancy.field.read(a, b));
  for (const [faceId, record] of arms.neutral.field.faces) {
    assert.deepEqual(record.magnetic, arms.vacancy.field.faces.get(faceId).magnetic);
  }
  const blank = arms.vacancy.field.read(...remote);
  const neutral = difference(arms.neutral.field.read(...remote), blank);
  const charged = difference(arms.charged.field.read(...remote), blank);
  history.push({step, neutral_minus_vacancy_thirds: showFraction(neutral),
                charged_minus_vacancy_thirds: showFraction(charged)});
  if (step === 6) break;
  for (const {field, stocks} of Object.values(arms)) {
    // Give every enrolled edge a chance to move the daughter without a booked exchange.
    for (const [a, b] of edges) {
      const receipt = field.compare(kernel, 'repair', stocks, a, b, 0);
      assert.deepEqual([receipt.term.left, receipt.term.right], receipt.before);
      assert.equal(receipt.term.amplitudeHalves, 2);
      assert.equal(receipt.term.changeThirds, 0);
    }
    field.step(rational(1, 3));
  }
}
assert.equal(history[0].charged_minus_vacancy_thirds, '0');
assert.equal(history[1].charged_minus_vacancy_thirds, '1/3');
console.log(JSON.stringify({source: donor, target, receiver: remote, face, remote_field: history}, null, 2));
