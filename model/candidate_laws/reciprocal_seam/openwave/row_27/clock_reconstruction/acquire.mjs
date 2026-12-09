#!/usr/bin/env node
// Run with Node 22+ and a byte-exact checkout of the pinned Collider revision.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const [colliderPath, mode = '--verify'] = process.argv.slice(2);
if (!colliderPath || !['--verify', '--write'].includes(mode)) {
  throw Error('Usage: node acquire.mjs COLLIDER_PATH [--verify|--write]');
}
const root = resolve(colliderPath);
const here = fileURLToPath(new URL('.', import.meta.url));
const sha256 = bytes => createHash('sha256').update(bytes).digest('hex');
// Public run manifest under local-replays/joined-law/20261203-electric-seams-v1/observations/level2.
const runBytes = readFileSync(resolve(here, 'level2-manifest.json'));
assert.equal(sha256(runBytes), '1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594');
const run = JSON.parse(runBytes);
assert.equal(run.release, '20261203-electric-seams-v1');
assert.equal(run.run, 'level2');
assert.equal(run.owners, 320);
const bytes = name => readFileSync(resolve(root, name));
const loadModule = name => import(pathToFileURL(resolve(root, name)).href);
const archivePath = 'science/reference_clock/results.json';
const archiveHash = '307a577472c0e18de5e23de912d9d2f442d096e68a112c22494699a1e8ed54a2';
const raw = bytes(archivePath);
assert.equal(sha256(raw), archiveHash);
const archive = JSON.parse(raw);
for (const [name, record] of Object.entries(archive.inputs)) {
  const input = bytes(name);
  assert.equal(input.length, record.bytes, name);
  assert.equal(sha256(input), record.sha256, name);
}
const {UnifiedInstrument, controlledResponse, NUMERICAL_TOLERANCE} = await loadModule('docs/LSS/work-bay-runtime.js');
const {strictBirths, mountedBirth, PIN} = await loadModule('docs/LSS/work-bay.js');
const kernel = (await WebAssembly.instantiate(bytes('docs/LSS/engine/lss.wasm'))).instance.exports;
assert.equal(PIN, '161baf823dbdb809627b254cf5c2020964460dc2');
const seed = run.seed;
assert.equal(String(seed), archive.sphere.seed);
const births = strictBirths(archive.sphere.level, seed);
assert.equal(births.length, archive.sphere.strictBirths);
const birth = births[archive.birth.index];
assert.deepEqual(birth.owners, [1, 66]);
assert.deepEqual(birth.slots, archive.birth.slots);
assert.deepEqual(birth.loads, archive.birth.loads);
assert.equal(birth.rank, 12);
const steps = 512;
const allowance = 0.0002;
const observations = [];
const scoring = [];
const extraRecords = [];

// Both binned outcomes and refusal have a committed entry. Compact records store
// their weights in this order; the fixed one-entry journal is checked before projection.
function weights(branches, setting) {
  assert.deepEqual(branches.map(b => b.outcome), [0, 1, 'refused']);
  for (const branch of branches) {
    const journal = branch.journal ?? branch.state.journal;
    assert.equal(journal.length, 1);
    const record = journal[0];
    assert.equal(record.operation, 'read');
    assert.equal(record.sequence, 0);
    assert.equal(record.setting, setting);
    assert.equal(record.outcome, branch.outcome);
    assert.equal(record.reason, null);
    assert.equal(record.probability, branch.probability);
    assert.ok(Math.abs(record.conditionalProbability - branch.probability) <= NUMERICAL_TOLERANCE);
  }
  const p = branches.map(b => b.probability);
  assert.ok(p.every(v => Number.isFinite(v) && 0 <= v && v <= 1));
  assert.ok(Math.abs(p[0]+p[1]+p[2]-1) <= NUMERICAL_TOLERANCE);
  assert.equal(p[2], 0);
  return p;
}

function register(suite, kind, owner, flux, coupling, exposure, lambda, before, after, tolerance) {
  assert.ok(tolerance <= allowance);
  assert.deepEqual(Object.keys(before), ['flux','phase']);
  assert.deepEqual(Object.keys(after), ['flux','phase','phase_y']);
  const id = sha256(JSON.stringify([suite, owner, flux, coupling, exposure])).slice(0,12);
  const hits = panel => Object.fromEntries(Object.entries(panel).map(([name, p]) => [name, p[0]]));
  observations.push({id, owner, initial:hits(before), final:hits(after)});
  scoring.push({id, owner, suite, kind, preparation:`owner:${owner}/flux:${flux}/coupling:${coupling}`,
    flux_thirds:flux, coupling, lambda:lambda === 0 ? 0 : lambda, exposure_over_pi:exposure});
  if (suite !== 'archive') extraRecords.push({id, initial:before, final:after});
}
for (const row of archive.panels) {
  const group = cohorts => Object.fromEntries(cohorts.map(c => [c.reader, weights(c.branches,c.setting)]));
  register('archive', row.role, row.readingOwner, row.incomingFluxThirds, row.coupling,
    [row.exposure.piNumerator,row.exposure.piDenominator], row.gDelta, group(row.initial.cohorts),
    group(row.terminal.cohorts),row.probabilityAllowance);
}

// Settings form a fixed grid independent of any outcome. Every preparation uses
// the registered birth, the upstream flux preparation, compiler and analyzer.
function acquire(mount, suite, kind, flux, coupling, exposure) {
  const instrument = new UnifiedInstrument({kernel, orientation:mount.orientation, incomingFlux:flux, backend:'auto'});
  const t = Math.PI * exposure[0] / exposure[1];
  const response = controlledResponse(instrument,{exposure:t, coupling, steps});
  assert.equal(response.controllerBudget.pulses, 3*steps);
  const commands = response.controllerBudget.ledger.map(({setting,theta}) => ({setting,theta}));
  const preparation = instrument.fluxPreparation(0);
  const terminal = instrument.phaseSequence(preparation, commands);
  const read = (state, reader) => {
    const analyzed = reader === 'phase_y' ? instrument.phase(state, 'flux', -Math.PI/2) : state;
    const setting = reader === 'flux' ? 'flux' : 'phase';
    return weights(instrument.read(analyzed, setting), setting);
  };
  const initial = {flux:read(preparation,'flux'), phase:read(preparation,'phase')};
  const final = {flux:read(terminal,'flux'), phase:read(terminal,'phase'), phase_y:read(terminal,'phase_y')};
  assert.ok(Math.abs(response.coupledReturn-final.flux[0]) <= NUMERICAL_TOLERANCE);
  const [kept,moved] = instrument.bay.labels.map(word => word[2]);
  assert.equal(kept, flux);
  const lambda = coupling*(kept**2-moved**2)/18;
  register(suite,kind,mount.owner,flux,coupling,exposure,lambda,initial,final,
    2*response.recordErrorBound+NUMERICAL_TOLERANCE);
}
for (const end of [0,1]) {
  const mount = mountedBirth(birth,end);
  for (const flux of [-3,0,3]) {
    for (const exposure of [[1,3],[5,8]]) acquire(mount,'crossed','scheduled',flux,1,exposure);
  }
  for (const flux of [-3,3]) acquire(mount,'crossed','zero_exposure',flux,1,[0,1]);
  for (const exposure of [[1,3],[5,3],[7,3]]) acquire(mount,'wrap','uncoupled',3,0,exposure);
}
assert.equal(observations.length,42);
assert.equal(new Set(observations.map(r => r.id)).size,42);
const sorted = records => records.sort((a,b) => a.id < b.id ? -1 : a.id > b.id ? 1 : 0);
function emit(name, data) {
  const path = resolve(here,name);
  const expected = JSON.stringify(data,null,2)+'\n';
  if (mode === '--write') {
    writeFileSync(path,expected);
    return;
  }
  const retained = JSON.parse(readFileSync(path,'utf8'));
  if (name === 'scoring.json') {
    assert.deepEqual(retained, data, name);
    return;
  }
  // The upstream replay compares calculated probabilities to 1e-12 across engines.
  // Keep the entire schema, cohort identities and binned outcomes exact.
  assert.equal(retained.cohorts.length, data.cohorts.length);
  for (const [i,row] of data.cohorts.entries()) {
    for (const epoch of ['initial','final']) {
      for (const [reader,value] of Object.entries(row[epoch])) {
        const got = retained.cohorts[i][epoch][reader];
        assert.equal(Array.isArray(got),Array.isArray(value));
        const actual = Array.isArray(got) ? got : [got];
        const reference = Array.isArray(value) ? value : [value];
        assert.equal(actual.length,reference.length);
        assert.ok(actual.every((p,j) => Number.isFinite(p) && 0 <= p && p <= 1 && Math.abs(p-reference[j]) <= 1e-12));
        if (Array.isArray(value)) {
          assert.equal(actual[2], 0, 'refusal branch on an admitted clock query');
          assert.ok(Math.abs(actual[0]+actual[1]-1) <= NUMERICAL_TOLERANCE);
        }
        retained.cohorts[i][epoch][reader] = value;
      }
    }
  }
  assert.deepEqual(retained,data,name);
}
emit('observations.json',{schema:'oph.reference_clock.observations.v1', probability_allowance:allowance, cohorts:sorted(observations)});
emit('scoring.json',{schema:'oph.reference_clock.scoring.v1', cohorts:sorted(scoring)});
emit('fresh-branches.json',{schema:'oph.reference_clock.fresh_branches.v1', outcomes:[0,1,'refused'], cohorts:sorted(extraRecords)});
console.log('Verified 20 archived panels and acquired 22 crossed, zero-exposure and winding controls.');
