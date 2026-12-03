// Replay the deposited empty-face comparisons in the production LDC player.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const assets = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS');
const { ElectricField, rational, materialTerms, showFraction } =
  await import(pathToFileURL(resolve(assets, 'electric-field.js')));
const wasm = readFileSync(resolve(assets, 'engine/lss.wasm'));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const receipt = JSON.parse(readFileSync(new URL('./native.json', import.meta.url)));
const loop = receipt.native_face;
const seams = loop.map((left, i) => [left, loop[(i + 1) % loop.length]]);
const add = (a, b) => rational(a.n * b.d + b.n * a.d, a.d * b.d);
const mul = (a, b) => rational(a.n * b.n, a.d * b.d);
const h = rational(1n, 3n);
const sum = values => values.reduce(add, rational(0n));

function energy(field) {
  const electric = seams.map(pair => field.read(...pair));
  const magnetic = field.faces.get(loop.join(',')).magnetic;
  const mixed = mul(rational(-1n, 3n), mul(magnetic, sum(electric)));
  const squared = sum([...electric, magnetic].map(value => mul(value, value)));
  return showFraction(mul(rational(1n, 18n), add(squared, mixed)));
}

for (const operation of ['repair', 'exchange']) {
  assert.deepEqual(materialTerms(kernel, operation, 0, 0), [
    { left: 0, right: 0, amplitudeHalves: 2, coin: null, collar: null, changeThirds: 0 },
  ]);
}

let checked = 0;
for (const trial of receipt.empty_receiver_comparisons) {
  const prepared = seams.map(([a, b]) => [a, b, rational(3 * trial.incoming_rim_flux_in_e)]);
  const field = new ElectricField(seams, [loop], prepared);
  const stocks = new Map(loop.map(site => [BigInt(site), 0]));
  assert.equal(energy(field), trial.observed_field_energy_initial_and_final);
  let comparisons = 0;
  for (let tick = 0; tick < trial.field_steps; tick++) {
    field.step(h);
    for (const [left, right] of seams) {
      for (const operation of ['repair', 'exchange']) {
        const reading = field.compare(kernel, operation, stocks, left, right, 0);
        assert.deepEqual(reading.prior, reading.outward);
        assert.equal(reading.term.left + reading.term.right, 0);
        comparisons++;
      }
    }
    assert.equal(energy(field), trial.observed_field_energy_initial_and_final);
  }
  assert.ok([...stocks.values()].every(stock => stock === 0));
  assert.equal(comparisons, trial.completed_material_comparisons);
  checked += comparisons;
}
console.log('Matched all ' + checked + ' vacant material comparisons and exact field budgets in LDC WebAssembly.');
