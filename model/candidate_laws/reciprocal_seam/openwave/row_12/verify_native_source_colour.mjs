// Independent collider kernel and local-outcome accounting for the midpoint strict-source comparison.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const ldc = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS');
const {materialTerms} = await import(pathToFileURL(resolve(ldc, 'electric-field.js')));
const wasm = readFileSync(resolve(ldc, 'engine/lss.wasm'));
assert.equal(createHash('sha256').update(wasm).digest('hex'), 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const receipt = JSON.parse(readFileSync(new URL('native-source-colour.json', import.meta.url)));
let branches = 0;
let swaps = 0;
for (const sample of receipt.cases) {
  const [active, held] = sample.starting_loads.map(load => load === 2 ? 6 : 0);
  const atFormation = sample.receiver === sample.partner;
  assert.deepEqual(sample.reader_rows_moving_then_partner, [sample.receiver, atFormation ? sample.source : sample.partner]);
  for (const term of materialTerms(kernel, 'repair', active, held)) {
    const observed = sample.native_birth_branches.find(b => b.moving === term.left && b.collar[0] === term.coin);
    assert.deepEqual([term.left, term.right, term.coin, term.collar, term.changeThirds], [observed.moving, observed.partner, ...observed.collar, observed.outward_thirds]);
    assert.equal(term.amplitudeHalves, Number(observed.amplitude.split('/')[0]));
    assert.equal(observed.amplitude.split('/')[1], '2');
    const possible = atFormation ? [term.right] : sample.settled_receiver_labels;
    for (const resident of possible) {
      const [swap] = materialTerms(kernel, 'exchange', term.left, resident);
      const [undo] = materialTerms(kernel, 'exchange', swap.left, swap.right);
      assert.deepEqual([swap.left, swap.right, undo.left, undo.right], [resident, term.left, term.left, resident]);
      assert.equal(swap.amplitudeHalves, 2);
      assert.equal(undo.changeThirds + swap.changeThirds, 0);
      const before = atFormation ? term.changeThirds : sample.source_outward_thirds[0];
      assert.deepEqual(observed.after_exchange_outward_thirds_on_birth_then_route, atFormation ?
        [before + swap.changeThirds] : [term.changeThirds, before + swap.changeThirds]);
      if (sample.sharp_birth_outward_thirds === term.changeThirds) {
        assert.deepEqual(sample.sharp_birth_word, [swap.right, term.right]);
        assert.equal(before + swap.changeThirds, sample.source_outward_thirds[1]);
      }
      swaps++;
    }
    branches++;
  }
  for (const [name, reading] of Object.entries(sample.readings)) {
    let admitted = 0, weak = 0, mixed = 0, equal = 0, oppositeZ = 0;
    for (const [basis, bin] of reading.local_joint_counts_by_basis.entries()) {
      let offered = 0;
      for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) {
        const n = bin[i][j];
        offered += n;
        if (i < 3 && j < 3) { admitted += n; if (i === j) equal += n; }
        else if (i >= 3 && j >= 3) { weak += n; if (!basis && i !== j) oppositeZ += n; }
        else { mixed += n; }
      }
      assert.equal(offered, receipt.shot_count_per_basis_per_arm);
    }
    assert.deepEqual([reading.both_colour, reading.both_weak, reading.one_colour, reading.equal_colour,
      reading.opposite_weak_z_in_computational_basis], [admitted, weak, mixed, equal, oppositeZ]);
    if (!admitted) assert.equal(reading.conditional_colour_odd_99, null);
    if (name === 'antisymmetric') assert.equal(equal, 0);
    if (name === 'symmetric') assert.ok(reading.conditional_colour_odd_99[1] < 0.03);
  }
}
console.log(`LDC/WASM agreed on ${branches} birth branches and ${swaps} outward/inverse stock exchanges. The four full local joint histograms reproduce every sector and coincidence count on all ${receipt.cases.length} routes.`);
