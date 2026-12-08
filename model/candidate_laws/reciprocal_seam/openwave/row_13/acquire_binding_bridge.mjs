// Read complete LDC primary/exchange columns and the pair instrument's reference action.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {execFileSync} from 'node:child_process';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [collider, action] = process.argv.slice(2);
assert(collider && ['--record', '--verify'].includes(action), 'Pass LDC path and --record or --verify.');
const ldcCommit = execFileSync('git', ['-C', collider, 'rev-parse', 'HEAD'], {encoding: 'utf8'}).trim();
assert.equal(ldcCommit, 'f83aeb4904beaea38672b5a3d8ba7ace2b48e734', 'Use the recorded LDC revision.');
const bytes = readFileSync(resolve(collider, 'docs/LSS/engine/lss.wasm'));
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
assert.equal(kernel.electric_abi_version(), 1);
assert.equal(kernel.coherent_abi_version(), 1);
const {UnifiedInstrument, UNIFIED_VERSION} = await import(pathToFileURL(resolve(collider, 'docs/LSS/work-bay-runtime.js')));
const sha = value => createHash('sha256').update(value).digest('hex');
const columns = {};
for (const [name, op] of [['repair', 0], ['exchange', 1]]) {
  columns[name] = [];
  for (let left = 0; left < 7; left++) for (let right = 0; right < 7; right++) {
    const count = kernel.electric_term_count(op, left, right);
    const terms = Array.from({length: count}, (_, branch) => Array.from({length: 6}, (_, field) =>
      kernel.electric_term_value(op, left, right, branch, field)));
    assert.equal(terms.reduce((a, term) => a + term[2] ** 2, 0), 4);
    if (name === 'repair' && left < 6 && right < 6) assert.deepEqual(terms, [[left, right, 2, -1, 0, 0]]);
    columns[name].push({left, right, terms});
  }
}
assert.deepEqual(columns.repair.find(row => row.left === 1 && row.right === 0).terms,
  [[1, 0, 2, -1, 0, 0]]);
assert.deepEqual(columns.exchange.find(row => row.left === 1 && row.right === 0).terms,
  [[0, 1, 2, -1, 0, -1]]);
const referenceDim = 5, dimension = 2 * referenceDim;
const density = new Float64Array(2 * dimension * dimension);
// A correlated reference tests a complete channel; a selected branch can steer it.
const amplitudes = Array.from({length: dimension}, (_, j) => j === 0 || j === 6 ? Math.SQRT1_2 : 0);
for (let i = 0; i < dimension; i++) for (let j = 0; j < dimension; j++) density[2 * (i * dimension + j)] = amplitudes[i] * amplitudes[j];
const marginal = rho => Array.from({length: 2 * referenceDim * referenceDim}, (_, index) => {
  const z = index % 2, entry = Math.floor(index / 2), i = Math.floor(entry / referenceDim), j = entry % referenceDim;
  return rho[2 * (i * dimension + j) + z] + rho[2 * ((i + referenceDim) * dimension + j + referenceDim) + z];
});
const original = marginal(density), rows = [];
for (const backend of ['js', 'wasm']) {
  const instrument = new UnifiedInstrument({kernel, backend});
  for (const setting of ['flux', 'phase']) for (const theta of [0, Math.PI / 6, -Math.PI / 2, Math.PI]) {
    const prepared = instrument.prepare(density, {referenceDim});
    const rotated = instrument.phase(prepared, setting, theta);
    const branches = instrument.read(rotated, setting);
    assert.deepEqual(branches.map(b => b.outcome), [0, 1, 'refused']);
    const sum = new Float64Array(density.length);
    for (const branch of branches) branch.state.density.forEach((v, i) => { sum[i] += v; });
    const residual = Math.max(...marginal(sum).map((v, i) => Math.abs(v - original[i])));
    assert(residual < 1e-12, 'A complete pair-only channel changed the retained reference.');
    rows.push({backend, setting, theta_over_pi: theta / Math.PI,
      absolute_branch_weights: branches.map(b => Number(b.probability.toFixed(14))),
      reference_marginal_unchanged_at_1e_12: true});
  }
}
const sources = ['src/electric.rs', 'src/coherent.rs', 'docs/LSS/work-bay.js', 'docs/LSS/work-bay-runtime.js'];
const report = {
  schema: 'oph.row13.ldc-binding-bridge.v1',
  ldc_commit: ldcCommit,
  engine_sha256: sha(bytes),
  input_sha256: Object.fromEntries(sources.map(path => [path, sha(readFileSync(resolve(collider, path)))])),
  runtime: UNIFIED_VERSION,
  charge_thirds: Array.from({length: 7}, (_, j) => kernel.electric_charge_thirds(j)),
  term_fields: ['left', 'right', 'amplitude_halves', 'coin_minus_one_if_absent', 'collar', 'outward_change_thirds'],
  columns,
  all_36_vacant_single_primary_columns_are_identity: true,
  changed_operation: {input: [1, 0], primary_output: [1, 0], booked_exchange_output: [0, 1]},
  reference_dimension: referenceDim,
  pair_code_dimension: 2,
  complete_reference_comparisons: rows,
  scope: 'Executed compiled local columns and pair-only quantum channels. No seven- or eight-stock interacting release is implemented by this acquisition.'
};
const output = new URL('ldc-binding-bridge.json', import.meta.url);
if (action === '--record') writeFileSync(output, JSON.stringify(report, null, 2) + '\n');
else assert.deepEqual(report, JSON.parse(readFileSync(output)));
console.log('49 primary and 49 exchange columns; 36 vacant/single identities; 16 complete retained-reference comparisons passed.');
