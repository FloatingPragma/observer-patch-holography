// What the work meter of the Large Defect Collider reads, at four settings (row 03, resonance on one cell).
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/cell_resonance/work_meter.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// Runs the collider's own module docs/LSS/work-meter.js on its registered Level 202 face camera, as the
// collider's tools/work-meter.mjs does, and checks two identities on every receipt: the field budget of a
// stage is the sum of the squared seam fluxes over 18, with the fluxes in thirds of e, and the change of the
// weight's rung is twice (supplied donor energy - supplied bank energy + supplied controller work - change
// of the field budget). The meter prices its own half-unit rung by these supplied energies and this declared
// budget. It takes no clock exposure and no cell generator.
// Writes work-meter.json beside this file.
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {readFile} from 'node:fs/promises';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const LSS = join(COLLIDER, 'docs/LSS');
const load = name => import(pathToFileURL(join(LSS, name)).href);
const {loadCamera} = await load('player-camera.js');
const {runWorkMeter, workMeterDefaults, workMeterSource} = await load('work-meter.js');
const {registeredSeeds} = await load('native-preparation.js');
const sha = path => createHash('sha256').update(readFileSync(path)).digest('hex');

const camera = await loadCamera('face', {base: pathToFileURL(join(LSS, 'data') + '/'),
  fetcher: async url => new Response(await readFile(url))});
const kernel = (await WebAssembly.instantiate(readFileSync(join(LSS, 'engine/lss.wasm')))).instance.exports;

// exact fractions in units of 1/72: fluxes are whole or half thirds, and budgets are multiples of 1/72
const in72 = text => { const [n, d = '1'] = text.split('/').map(Number); if ((72 * n) % d) throw Error('grid'); return 72 * n / d; };
const squares72 = fluxes => fluxes.reduce((sum, text) => {
  const [n, d = '1'] = text.split('/').map(Number);
  if ((4 * n * n) % (d * d)) throw Error('grid');
  return sum + 4 * n * n / (d * d);                      // 72 * E^2 / 18
}, 0);

const settings = [
  {name: 'default: balanced circulation, supplied energies 2 and 1', config: {}},
  {name: 'equal supplied energies, circulation 0', config: {circulation: 0, donorExcess: 1, bankExcess: 1}},
  {name: 'equal supplied energies, circulation -3', config: {circulation: -3, donorExcess: 1, bankExcess: 1}},
  {name: 'default, coupling disconnected', config: {connected: false}},
];
const rows = settings.map(({name, config}) => {
  const receipt = runWorkMeter(kernel, camera, {...workMeterDefaults, ...config});
  for (const reading of receipt.readings)
    if (squares72(reading.seamFluxThirds) !== in72(reading.fieldEnergy)) throw Error('The field budget is not the sum of squares over 18.');
  const [ready, next] = receipt.readings, c = receipt.config;
  const row = {setting: name, circulation: c.circulation, supplied_donor_energy: c.donorExcess,
    supplied_bank_energy: c.bankExcess, supplied_controller_work: c.controllerWork, coupling_connected: c.connected,
    stage_after_ready: next.stage, field_budget_at_ready: ready.fieldEnergy, field_budget_after: next.fieldEnergy,
    weight_rung_at_ready: ready.weightRung, weight_rung_after: next.weightRung};
  if (next.stage === 'Forward transfer') {
    const predicted = 2 * (c.donorExcess - c.bankExcess + c.controllerWork) - (in72(next.fieldEnergy) - in72(ready.fieldEnergy)) / 36;
    if (next.weightRung - ready.weightRung !== predicted) throw Error('The rung change is not the supplied balance.');
    row.rung_change_equals_twice_supplied_energies_less_budget_change = true;
    row.inverse_transfer_restores_the_rung = receipt.readings.at(-1).weightRung === ready.weightRung;
  }
  return row;
});
const sample = runWorkMeter(kernel, camera, workMeterDefaults);

// JSON text: one line for a list that holds no object, for a short object and for a row of plain values
const isObject = v => v !== null && typeof v === 'object' && !Array.isArray(v);
const holdsObject = v => isObject(v) || (Array.isArray(v) && v.some(holdsObject));
const flatText = v => Array.isArray(v) ? '[' + v.map(flatText).join(', ') + ']'
  : isObject(v) ? '{' + Object.entries(v).map(([k, x]) => JSON.stringify(k) + ': ' + flatText(x)).join(', ') + '}'
  : JSON.stringify(v);
function compact(value, indent = 0) {
  const flat = flatText(value);
  const plain = isObject(value) && !Object.values(value).some(v => v !== null && typeof v === 'object');
  if (!holdsObject(value) || flat.length + indent <= (plain ? 360 : 118)) return flat;
  const pad = ' '.repeat(indent + 1);
  const lines = isObject(value)
    ? Object.entries(value).map(([k, v]) => pad + JSON.stringify(k) + ': ' + compact(v, indent + 1))
    : value.map(v => pad + compact(v, indent + 1));
  return (isObject(value) ? '{\n' : '[\n') + lines.join(',\n') + '\n' + ' '.repeat(indent) + (isObject(value) ? '}' : ']');
}

const result = {
  release: workMeterSource.release, run: workMeterSource.run, seed: registeredSeeds.level202,
  run_manifest_sha256: workMeterSource.manifestSha256, camera_sha256: camera.cameraSha256,
  inputs_sha256: Object.fromEntries(['work-meter.js', 'electric-field.js', 'player-camera.js', 'engine/lss.wasm',
    'data/player-electric/face.json'].map(name => ['large-defect-collider/docs/LSS/' + name, sha(join(LSS, name))])),
  donor: workMeterSource.donor, bank: workMeterSource.bank, herald: workMeterSource.herald,
  weight: {rungs: sample.maxRung + 1, spacing_in_bench_units: sample.weightGap, initial_rung: workMeterDefaults.initialRung},
  seams_in_the_field_budget: sample.orientedSeams.length,
  field_budget: 'sum over the seams of E^2 / 18 in bench units, E in thirds of e (checked on every stage of every receipt)',
  provenance_stated_by_the_meter: sample.provenance,
  native_donor_removal_energy_stated_by_the_meter: sample.nativeDonorRemovalEnergy,
  settings: rows,
};
writeFileSync(join(HERE, 'work-meter.json'), compact(result) + '\n');
console.log(compact(result));
