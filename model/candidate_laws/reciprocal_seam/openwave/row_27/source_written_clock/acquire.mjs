#!/usr/bin/env node
// Return the two stocks of the booked gateway of owners 64 and 67 around the face of the pair clock and read the clock.
// Run with Node 22+ on a byte-exact (LF) checkout of the pinned Large Defect Collider revision.
import assert from 'node:assert/strict';
import {createHash, randomBytes} from 'node:crypto';
import {existsSync, readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

export const COLLIDER = '6984338a4bc666d2dd3816012174076f7d137806';
// The instrument, kernel and reference-clock files are byte-identical at 2797d7aa87c66a8d0daf24219ffc6118add5ea14,
// the revision of the reference-clock study and of the pair-clock reconstruction.
const INPUTS = {
  'docs/LSS/work-bay-runtime.js': 'c9155b8d08f04e12f94aed70554b66ece2add516bc779e19444f8a28ba5c248a',
  'docs/LSS/work-bay.js': 'abfa5923c5220871ef23eeda3f6d88d944118a27357dccba313391328d6d8f9f',
  'docs/LSS/electric-field.js': '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6',
  'docs/LSS/native-settlement.js': '7bd692b9b90cf0adfe6db1a13e312921e8e8742a1aa9a33de92792a05780b56c',
  'docs/LSS/native-preparation.js': 'f9237f597def927d38e59119106f3dc833ffd17a07743161613564a35e65fed6',
  'docs/LSS/whole-sphere.js': '6dc15e5caa1d1525ed6de7e2e799b5001f9644f5be9f472c3cc607380afe34c3',
  'docs/LSS/sphere-frame.js': '4a71efb45a73dc566d33c6e50009900f95ee7dc16f7dbeee9fe1f661f537efb0',
  'docs/LSS/sphere-geometry.js': '6f9fee813ea1e3665991391be7ca8934a71d87e36f6ccf8a54224ab68dc45bdf',
  'docs/LSS/causal-set.js': '0634517d1292858762860dd4e4392dddc95a2f5d69a20031c44846055a949532',
  'docs/LSS/sphere-field.js': 'f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e',
  'docs/LSS/engine/lss.wasm': '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916',
  'docs/LSS/engine/module.json': '290d84c11a72190aad6bb80e50afdcc182e6bad82bf3468ad827a7b936c65345',
  'docs/LSS/data/player-electric/birth-level2.json': '6e8168ffcfda15e036368a0765b8906f05d1feae728cd26b96fcffc0b3f5524d',
  'docs/LSS/data/player-electric/manifest.json': '7c894e222c2ec37a622f4a294868f983c25a73519d8206b102490abdb2dc2757',
  'science/reference_clock/results.json': '307a577472c0e18de5e23de912d9d2f442d096e68a112c22494699a1e8ed54a2',
};

const [colliderPath, mode = '--verify'] = process.argv.slice(2);
if (!colliderPath || !['--verify', '--write'].includes(mode)) {
  throw Error('Usage: node acquire.mjs COLLIDER_PATH [--verify|--write]');
}
const root = resolve(colliderPath);
const here = fileURLToPath(new URL('.', import.meta.url));
const sha256 = bytes => createHash('sha256').update(bytes).digest('hex');
const bytes = name => readFileSync(resolve(root, name));
for (const [name, digest] of Object.entries(INPUTS)) assert.equal(sha256(bytes(name)), digest, name);
const loadModule = name => import(pathToFileURL(resolve(root, name)).href);

// Public run manifest under local-replays/joined-law/20261203-electric-seams-v1/observations/level2.
const runBytes = readFileSync(resolve(here, '../clock_reconstruction/level2-manifest.json'));
assert.equal(sha256(runBytes), '1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594');
const run = JSON.parse(runBytes);
assert.deepEqual([run.release, run.run, run.owners], ['20261203-electric-seams-v1', 'level2', 320]);
const SEED = BigInt(run.seed), LEVEL = 2;

const {UnifiedInstrument, controlledResponse, NUMERICAL_TOLERANCE} = await loadModule('docs/LSS/work-bay-runtime.js');
const {strictBirths, mountedBirth, PIN, CHARGE_THIRDS, STOCK} = await loadModule('docs/LSS/work-bay.js');
const {ElectricField, materialTerms, rational, showFraction} = await loadModule('docs/LSS/electric-field.js');
const {nativeRegion, settle} = await loadModule('docs/LSS/native-settlement.js');
const {sphereChart, faceCycle, SphereField} = await loadModule('docs/LSS/sphere-field.js');
const kernel = (await WebAssembly.instantiate(bytes('docs/LSS/engine/lss.wasm'))).instance.exports;
assert.equal(PIN, '161baf823dbdb809627b254cf5c2020964460dc2');

// ---- the sphere, its registered sharp electric cohort and the clock pair -----------------------
const region = nativeRegion({level: LEVEL, seed: String(SEED)}), settled = settle(region), OWNERS = region.owners;
assert.equal(OWNERS, run.owners);
const peerOf = (owner, slot) => region.peers[3 * owner + slot];
const status = (owner, slot) => settled.words[3 * owner + slot] >> 4; // 0 quiet, 1 strict, 3 abstained
const seams = [], strictSeams = [];
for (let a = 0; a < OWNERS; a++) for (let slot = 0; slot < 3; slot++) {
  const b = peerOf(a, slot);
  if (a < b && status(a, slot) !== 3) seams.push([a, b]);
  if (a < b && status(a, slot) === 1) strictSeams.push([a, b]);
}
for (const list of [seams, strictSeams]) list.sort((x, y) => x[0] - y[0] || x[1] - y[1]);
const neighbours = Array.from({length: OWNERS}, () => []);
for (const [a, b] of seams) { neighbours[a].push(b); neighbours[b].push(a); }
const births = strictBirths(LEVEL, String(SEED)), birth = births[0];
assert.deepEqual([birth.owners, birth.loads, birth.rank], [[1, 66], [2, 0], 12]);
assert.equal(strictSeams.length, births.length);

// The registered draws of model/candidate_laws/reciprocal_seam: coupled/electric_run.cpp (single_charge)
// and electric.py (sharp_readings). One byte of SHA-256 over the domain, its NUL and four little-endian words.
function draw(domain, shot, a, b) {
  const head = Buffer.from(domain + '\0', 'latin1'), input = Buffer.alloc(head.length + 32);
  head.copy(input);
  [SEED, BigInt(shot), BigInt(a), BigInt(b)].forEach((word, i) => input.writeBigUInt64LE(word, head.length + 8 * i));
  return createHash('sha256').update(input).digest()[0];
}
function singleLabel(shot, owner) {
  for (let trial = 0; ; trial++) {
    const byte = draw('reciprocal-seam-electric-stock', shot, owner, trial);
    if (byte < 255) return 1 + byte % 5;
  }
}
// The sharp stocks and primary flux changes of one shot. `clockWord` fixes the word of the clock pair:
// 0 keeps the link of seam 1-66, 1 has exchanged the weak stocks and moved one charge unit.
function cohort(shot, clockWord) {
  const stocks = new Map(), flux = [];
  for (let owner = 0; owner < OWNERS; owner++) {
    const home = settled.home[owner];
    stocks.set(BigInt(owner), home === 1 ? singleLabel(shot, owner) : home === 2 ? STOCK.double : STOCK.vacancy);
  }
  for (const [a, b] of strictSeams) {
    const clock = a === birth.owners[0] && b === birth.owners[1];
    const double = settled.home[a] === 2 ? a : b, vacancy = double === a ? b : a;
    // sharp_readings sorts the two flux changes of each end, so the bit selects the move when the double is the smaller owner.
    const moved = clock ? clockWord : (draw('reciprocal-seam-electric', shot, a, b) & 1) ^ (double === a ? 0 : 1);
    // The double keeps the lower weak stock when the link is unchanged and holds the upper one after the move.
    stocks.set(BigInt(double), moved ? STOCK.up : STOCK.down);
    stocks.set(BigInt(vacancy), moved ? STOCK.down : STOCK.up);
    if (moved) flux.push([double, vacancy, rational(3)]);
  }
  return {stocks, field: new ElectricField(seams, [], flux)};
}
const chargeOf = stock => CHARGE_THIRDS[stock];

// The archived Level 2 camera holds shot 0. Every owner's wiring, service words, ranks, charges and primary
// flux readings of the seed replay and of the registered draws have to equal the archived rows.
const camera = JSON.parse(bytes('docs/LSS/data/player-electric/birth-level2.json'));
assert.deepEqual([camera.release, camera.run, camera.seed, camera.nodes.length], [run.release, 'level2', run.seed, OWNERS]);
assert.equal(camera.source_sha256, run.files['level2/level2-seed2026120113.npz'].sha256);
const archived = new Map(camera.nodes.map(row => [row[0], row]));
const MISSING = -128;
let archivedFields = 0;
{
  const {stocks, field} = cohort(0, draw('reciprocal-seam-electric', 0, ...birth.owners) & 1);
  for (let owner = 0; owner < OWNERS; owner++) {
    const [, , , , peers, reverse, words, ranks, electric] = archived.get(owner);
    const home = settled.home[owner], initial = home === 1 ? chargeOf(singleLabel(0, owner)) : home === 2 ? -3 : 0;
    assert.deepEqual([electric[5], electric[6]], [initial, chargeOf(stocks.get(BigInt(owner)))], 'charges of owner ' + owner);
    for (let slot = 0; slot < 3; slot++) {
      assert.deepEqual([peers[slot], reverse[slot], words[slot]],
        [peerOf(owner, slot), region.back[3 * owner + slot], settled.words[3 * owner + slot]]);
      const enrolled = status(owner, slot) !== 3;
      assert.equal(ranks[slot], enrolled ? settled.ranks[3 * owner + slot] : 0);
      assert.equal(electric[slot], enrolled ? Number(field.read(owner, peerOf(owner, slot)).n) : MISSING);
    }
    archivedFields += 2 + 3 * 5;
  }
}

// ---- the source: the stocks of the booked gateway of owners 64 and 67, and their ways home ----------
// The terminal stage of the release books one full exchange and its inverse on this gateway. The electric
// archive holds the same record at both ends. The material rows name owner 67 as the source of the booking.
const GATEWAY = [64, 67], CLOCK_FACE = [64, 0, 3, 1, 66, 67], OTHER_FACE = [64, 48, 51, 50, 65, 67];
const tour = route => route.slice(1).map((b, i) => [route[i], b]);
const back = steps => [...steps].reverse().map(([a, b]) => [b, a]);
// Exchange the two ends of a route: carry the first stock to the far end, then carry the far stock home.
const transposition = route => [...tour(route), ...back(tour(route).slice(0, -1))];
const WORDS = {
  untouched: [],
  gateway_return: [GATEWAY, [...GATEWAY].reverse()],
  clock_face_plus: [GATEWAY, ...transposition(CLOCK_FACE)],
  clock_face_minus: [...transposition(CLOCK_FACE), GATEWAY],
  other_face_plus: [GATEWAY, ...transposition(OTHER_FACE)],
  backtrack: [...tour(CLOCK_FACE), ...back(tour(CLOCK_FACE))],
  pair_circuit: [[1, 66], ...transposition([1, 3, 0, 64, 67, 66])],
};
// The change of owner 1's outward link toward 66 in units of the charge difference of the stocks of 64 and 67:
// the net number of times the stock of 64 enters owner 1 across the clock seam.
const WINDING = {untouched: 0, gateway_return: 0, clock_face_plus: 1, clock_face_minus: -1, other_face_plus: 0, backtrack: 0};
for (const route of [CLOCK_FACE, OTHER_FACE]) {
  for (const [a, b] of [...tour(route), [route.at(-1), route[0]]]) assert.ok(neighbours[a].includes(b), 'enrolled face seam');
}
{
  // Both ends hold the booked slot of this gateway and the readings of its idle exchange and inverse.
  const [e64, e67] = GATEWAY.map(owner => archived.get(owner)[8]);
  assert.deepEqual([peerOf(64, e64[7]), peerOf(67, e67[7])], [67, 64]);
  assert.deepEqual([e64[3], e64[4], e67[3], e67[4]], [-1, 0, 1, 0]);
  // Every exchange of the shipped kernel is one unit term that swaps the stocks and moves their charge difference.
  for (let a = 0; a < 7; a++) for (let b = 0; b < 7; b++) {
    const terms = materialTerms(kernel, 'exchange', a, b);
    assert.deepEqual(terms, [{left: b, right: a, amplitudeHalves: 2, coin: null, collar: null, changeThirds: chargeOf(b) - chargeOf(a)}]);
  }
}
// The simple cycles of six enrolled seams through seam 1-66, and those through the booked gateway.
function hexagons(a, b) {
  const found = [];
  const walk = path => {
    const head = path.at(-1);
    if (path.length === 6) { if (neighbours[head].includes(path[0])) found.push(path); return; }
    for (const next of neighbours[head]) if (!path.includes(next)) walk([...path, next]);
  };
  walk([b, a]);
  return found.map(path => [...path].sort((x, y) => x - y).join(','));
}
const sorted = face => [...face].sort((x, y) => x - y).join(',');
assert.deepEqual(hexagons(1, 66), [sorted(CLOCK_FACE)]);
assert.deepEqual(hexagons(64, 67).sort(), [sorted(CLOCK_FACE), sorted(OTHER_FACE)].sort());

const fraction = value => showFraction(value);
const linkEnergy = field => { // sum of E^2/18 over the enrolled seams, the declared link energy of the clock circuit
  let n = 0n, d = 1n;
  for (const [a, b] of seams) { const e = field.read(a, b); n = n * e.d * e.d + e.n * e.n * d; d *= e.d * e.d; }
  return rational(n, 18n * d);
};
const minus = (x, y) => rational(x.n * y.d - y.n * x.d, x.d * y.d);
const divergence = (field, owner) => neighbours[owner].reduce((sum, peer) => {
  const e = field.read(owner, peer); return rational(sum.n * e.d + e.n * sum.d, sum.d * e.d);
}, rational(0));

// Run one word on one sharp cohort with the kernel's own exchange and keep the receipt of every step.
function transport(name, shot, clockWord) {
  const {stocks, field} = cohort(shot, clockWord), prior = new Map(stocks);
  const before = new ElectricField(seams, [], seams.map(([a, b]) => [a, b, field.read(a, b)]));
  const energies = [linkEnergy(field)];
  const ledger = WORDS[name].map(([a, b]) => {
    const step = field.compare(kernel, 'exchange', stocks, a, b, 0);
    energies.push(linkEnergy(field));
    return {seam: [a, b], stocks_before: step.before, stocks_after: [step.term.left, step.term.right],
      charge_entering_first_thirds: step.term.changeThirds, outward_before: fraction(step.prior),
      outward_after: fraction(step.outward), peer_reads: fraction(step.peer)};
  });
  const moved = [...prior].filter(([owner, stock]) => stocks.get(owner) !== stock).map(([owner]) => Number(owner));
  const changed = seams.map(([a, b]) => [a, b, fraction(minus(field.read(a, b), before.read(a, b)))]).filter(row => row[2] !== '0');
  for (let owner = 0; owner < OWNERS; owner++) {
    // Gauss: the outward readings of every owner change by the change of its own charge.
    const charge = chargeOf(stocks.get(BigInt(owner))) - chargeOf(prior.get(BigInt(owner)));
    assert.equal(fraction(minus(divergence(field, owner), divergence(before, owner))), String(charge));
  }
  return {stocks, field, before, ledger, moved, changed, energies, work: minus(energies.at(-1), energies[0])};
}

// ---- the mount: compile the bay at the link value that the reading owner's own seam holds --------
const STEPS = 512, ALLOWANCE = 0.0002, COUPLING = 1;
const VISITS = {zero: [0, 1], calibration: [1, 2], held_short: [1, 3], held_long: [5, 8]};
function weights(branches, setting) {
  // Every query here is admitted, and the instrument then gives the refusal branch no weight.
  assert.deepEqual(branches.map(b => b.outcome), [0, 1, 'refused']);
  for (const branch of branches) {
    const journal = branch.state.journal;
    assert.equal(journal.length, 1);
    assert.deepEqual([journal[0].operation, journal[0].sequence, journal[0].setting, journal[0].outcome, journal[0].reason],
      ['read', 0, setting, branch.outcome, null]);
    assert.equal(journal[0].probability, branch.probability);
  }
  const p = branches.map(b => b.probability);
  assert.ok(p.every(v => Number.isFinite(v) && 0 <= v && v <= 1) && Math.abs(p[0] + p[1] - 1) <= NUMERICAL_TOLERANCE);
  assert.equal(p[2], 0);
  return p;
}
function mount(end, words) {
  const {owner, peer, orientation} = mountedBirth(birth, end);
  // The two transported words as this owner reads them: its stock, its peer's stock and its outward link.
  const read = words.map(({stocks, field}) => [stocks.get(BigInt(owner)), stocks.get(BigInt(peer)), field.read(owner, peer)]);
  const transported = read.map(([own, far, link]) => [own, far, fraction(link)]);
  if (read.some(([, , link]) => link.d !== 1n)) return {owner, peer, orientation, transported, refusal: 'a link value is no whole number of charge thirds'};
  const instrument = new UnifiedInstrument({kernel, orientation, incomingFlux: Number(read[0][2].n), backend: 'auto'});
  const code = instrument.bay.labels.map(([own, far, link]) => [own, far, String(link)]);
  if (JSON.stringify(code) !== JSON.stringify(transported)) {
    return {owner, peer, orientation, transported, bay_code_at_kept_link: code, refusal: 'the transported words are no pair code of any incoming link value'};
  }
  return {owner, peer, orientation, transported, bay_code: code, outward_link_thirds: Number(read[0][2].n), instrument};
}
function clock(instrument, exposure) {
  const t = Math.PI * exposure[0] / exposure[1];
  const response = controlledResponse(instrument, {exposure: t, coupling: COUPLING, steps: STEPS});
  assert.equal(response.controllerBudget.pulses, 3 * STEPS);
  const commands = response.controllerBudget.ledger.map(({setting, theta}) => ({setting, theta}));
  const preparation = instrument.fluxPreparation(0), terminal = instrument.phaseSequence(preparation, commands);
  const read = (state, reader) => {
    const analyzed = reader === 'phase_y' ? instrument.phase(state, 'flux', -Math.PI / 2) : state;
    const setting = reader === 'flux' ? 'flux' : 'phase';
    return weights(instrument.read(analyzed, setting), setting);
  };
  const initial = {flux: read(preparation, 'flux'), phase: read(preparation, 'phase')};
  const final = {flux: read(terminal, 'flux'), phase: read(terminal, 'phase'), phase_y: read(terminal, 'phase_y')};
  assert.ok(Math.abs(response.coupledReturn - final.flux[0]) <= NUMERICAL_TOLERANCE);
  assert.ok(2 * response.recordErrorBound + NUMERICAL_TOLERANCE <= ALLOWANCE);
  const [kept, moved] = instrument.bay.labels.map(word => word[2]);
  return {initial, final, lambda: COUPLING * (kept ** 2 - moved ** 2) / 18};
}

// ---- arms: every return on shot 0, and the face return on the first shot of each charge-difference class ----
const sourceOf = shot => {
  const labels = GATEWAY.map(owner => singleLabel(shot, owner)), charges = labels.map(chargeOf);
  return {labels, charges, difference: charges[0] - charges[1]};
};
const classes = new Map();
for (let shot = 0; shot < 64; shot++) {
  const {difference} = sourceOf(shot);
  if (!classes.has(difference)) classes.set(difference, shot);
}
assert.deepEqual([...classes].sort((x, y) => x[0] - y[0]), [[-4, 3], [-3, 13], [-1, 7], [0, 4], [1, 0], [3, 45], [4, 1]]);
const ARMS = [...Object.keys(WORDS).map(word => [word, 0]),
  ...[...classes.values()].filter(shot => shot).sort((x, y) => x - y).map(shot => ['clock_face_plus', shot])];

// Record names are digests salted with a value that only the setting key holds, so the observations name no setting.
const keyFile = resolve(here, 'scoring.json'), kept = existsSync(keyFile) ? JSON.parse(readFileSync(keyFile, 'utf8')).salt : undefined;
if (mode === '--verify') assert.match(kept ?? '', /^[0-9a-f]{32}$/, 'the setting key holds the salt of the record names');
const SALT = kept ?? randomBytes(16).toString('hex');
const id = parts => sha256(JSON.stringify([SALT, ...parts])).slice(0, 12);
const observations = [], scoring = [], branchRecords = [], sourceMap = [];
for (const [word, shot] of ARMS) {
  const source = sourceOf(shot), words = [0, 1].map(clockWord => transport(word, shot, clockWord));
  const mounts = [0, 1].map(end => mount(end, words));
  // The difference of the link energies of the two words before the word and after each exchange.
  const gap = words[0].energies.map((energy, step) => fraction(minus(words[1].energies[step], energy)));
  const arm = {arm: word, shot, source, swaps: WORDS[word].length, word_energy_gap: gap,
    words: words.map((w, clockWord) => ({clock_word: clockWord, owners_with_changed_stock: w.moved,
      seam_changes_thirds: w.changed, electric_work: fraction(w.work), ledger: w.ledger})),
    mounts: mounts.map(({instrument, ...record}) => record)};
  sourceMap.push(arm);
  for (const w of words) assert.deepEqual(w.moved, [], 'every stock returns');
  if (word === 'pair_circuit') {
    assert.ok(mounts.every(m => m.refusal === 'the transported words are no pair code of any incoming link value'));
    continue;
  }
  const expected = WINDING[word] * source.difference; // change of the outward link of owner 1 toward 66
  for (const [clockWord, w] of words.entries()) {
    const face = word.startsWith('other_face') ? OTHER_FACE : CLOCK_FACE;
    const loop = word.endsWith('_plus') || word.endsWith('_minus') ? [...tour(face), [face.at(-1), face[0]]] : [];
    const turn = word.endsWith('_minus') ? -1 : 1; // _plus leaves the charge difference on every seam along the route
    assert.deepEqual(w.changed.map(([a, b, v]) => [a, b, Number(v)]).sort(),
      (source.difference ? loop.map(([a, b]) => a < b ? [a, b, turn * source.difference] : [b, a, -turn * source.difference]) : []).sort());
    assert.equal(fraction(w.field.read(1, 66)), String(3 * clockWord + expected));
  }
  for (const m of mounts) {
    assert.equal(m.refusal, undefined);
    assert.equal(m.outward_link_thirds, m.owner === 1 || !expected ? expected : -expected); // the two ends read opposite signs
    for (const [role, exposure] of Object.entries(VISITS)) {
      const {initial, final, lambda} = clock(m.instrument, exposure);
      const row = id(['source-written-clock', word, shot, m.owner, exposure]), group = id(['cohort', word, shot]);
      const hits = panel => Object.fromEntries(Object.entries(panel).map(([reader, p]) => [reader, p[0]]));
      observations.push({id: row, cohort: group, owner: m.owner, role, initial: hits(initial), final: hits(final)});
      scoring.push({id: row, cohort: group, owner: m.owner, role, arm: word, shot, exposure_over_pi: exposure,
        source_labels: source.labels, source_charge_difference_thirds: source.difference,
        winding_on_clock_seam: WINDING[word], outward_link_thirds: m.outward_link_thirds, lambda});
      branchRecords.push({id: row, initial, final});
    }
  }
}
assert.equal(observations.length, 12 * 2 * 4);
assert.equal(new Set(observations.map(r => r.id)).size, observations.length);

// Tie to the reference-clock archive: at the booked exposure pi/2 the untouched pair and the two sources of
// three thirds have to return the archived cohorts of the prepared link values 0, +3 and -3.
const archive = JSON.parse(bytes('science/reference_clock/results.json'));
let archivedPanels = 0, archiveDifference = 0;
const archivedCohorts = new Set();
for (const key of scoring.filter(row => row.role === 'calibration' && [0, 3, -3].includes(row.outward_link_thirds))) {
  const panel = archive.panels.find(p => p.readingOwner === key.owner && p.incomingFluxThirds === key.outward_link_thirds &&
    p.coupling === COUPLING && p.exposure.piNumerator === 1 && p.exposure.piDenominator === 2);
  const fresh = branchRecords.find(r => r.id === key.id);
  for (const group of panel.terminal.cohorts) for (const [i, branch] of group.branches.entries()) {
    archiveDifference = Math.max(archiveDifference, Math.abs(branch.probability - fresh.final[group.reader][i]));
  }
  archivedPanels++;
  archivedCohorts.add(archive.panels.indexOf(panel));
}
assert.ok(archivedPanels === 14 && archivedCohorts.size === 6 && archiveDifference <= 1e-12);

// ---- scope: the written loop under the area-weighted face step of the declared chart (construction c2) ----
// The step is linear and acts here on the change that the word wrote: the part of owner 1's reading toward
// 66 that comes from the word, after each step.
const chart = sphereChart({level: LEVEL, seed: String(SEED)});
function afterSteps(word, steps = 8) {
  const {changed} = transport(word, 0, 0), field = new SphereField(chart);
  for (const [a, b, value] of changed) {
    const dart = [0, 1, 2].map(slot => 3 * a + slot).find(d => chart.peers[d] === b && chart.seamOfDart[d] >= 0);
    field.kickSeam(chart.seamOfDart[dart], rational(BigInt(value)));
  }
  const readings = [fraction(field.read(1, 66))];
  for (let n = 0; n < steps; n++) { field.step(); readings.push(fraction(field.read(1, 66))); }
  return readings;
}
const refusesFraction = (() => {
  try { new UnifiedInstrument({kernel, orientation: 'double_to_vacancy', incomingFlux: 2 / 7, backend: 'auto'}); } catch { return true; }
  return false;
})();
assert.ok(refusesFraction, 'the commissioned bay admits whole thirds only');
const fieldSteps = {step: '1/3', chart: 'seeded Level 2 chart of observer 0, faces joined across gateways that are no seams, area the corner count over six',
  change_of_owner_1_reading_toward_66: Object.fromEntries(['clock_face_plus', 'other_face_plus'].map(word => [word, afterSteps(word)])),
  bay_refuses_link_two_sevenths: refusesFraction};

// ---- census: the same return through every strict birth seam of the registered spheres ---------------
// On each sphere of Levels 1 to 4, shot 0: every birth whose seam borders an elementary face, every
// adjacent pair of that face away from the two clock owners. The smaller owner's stock is exchanged with
// the larger owner's and the two return around the face. Each return has to restore the stocks of the
// face, shift both clock words by the same signed charge difference and mount at both ends.
const instruments = new Map();
function compiled(orientation, incomingFlux) {
  const key = orientation + ':' + incomingFlux;
  if (!instruments.has(key)) instruments.set(key, new UnifiedInstrument({kernel, orientation, incomingFlux, backend: 'auto'}).bay.labels);
  return instruments.get(key);
}
function census(level) {
  const sphere = nativeRegion({level, seed: String(SEED)}), record = settle(sphere), chart = sphereChart({level, seed: String(SEED)});
  const born = strictBirths(level, String(SEED));
  const base = Array.from({length: sphere.owners}, (_, owner) =>
    record.home[owner] === 1 ? singleLabel(0, owner) : record.home[owner] === 2 ? STOCK.double : STOCK.vacancy);
  const drawn = new Map(); // strict seam -> [double, vacancy, moved in shot 0]
  for (const {owners: [x, y], loads} of born) {
    const double = loads[0] === 2 ? x : y, vacancy = double === x ? y : x;
    const moved = (draw('reciprocal-seam-electric', 0, x, y) & 1) ^ (double === x ? 0 : 1);
    drawn.set(x + ',' + y, [double, vacancy, moved]);
    base[double] = moved ? STOCK.up : STOCK.down; base[vacancy] = moved ? STOCK.down : STOCK.up;
  }
  const tally = {level, owners: sphere.owners, births: born.length, births_with_a_face: 0, birth_faces_by_size: {}, returns: 0,
    unequal_charges: 0, mount_checks: 0, link_changes_thirds: new Set()}, rows = [], distinct = new Set();
  for (const one of born) {
    const [p, q] = one.owners, [double, vacancy] = drawn.get(p + ',' + q);
    const dart = [0, 1, 2].map(slot => 3 * p + slot).find(d => chart.peers[d] === q && chart.seamOfDart[d] >= 0);
    if (dart === undefined) continue;
    const seam = chart.seamOfDart[dart];
    const faces = [...new Set([chart.left[seam], chart.right[seam]])].filter(f => f >= 0 && chart.nativesIn[f] === 1);
    if (faces.length) tally.births_with_a_face++;
    for (const face of faces) {
      const cycle = faceCycle(chart, face), size = cycle.length;
      tally.birth_faces_by_size[size] = (tally.birth_faces_by_size[size] ?? 0) + 1;
      distinct.add(face);
      for (let j = 0; j < size; j++) {
        const pair = [cycle[j], cycle[(j + 1) % size]];
        if (pair.includes(p) || pair.includes(q)) continue;
        const [a, b] = pair.sort((x, y) => x - y), at = cycle.indexOf(a), step = cycle[(at + 1) % size] === b ? -1 : 1;
        const route = Array.from({length: size}, (_, k) => cycle[((at + step * k) % size + size) % size]); // the long way from a to b
        assert.equal(route.at(-1), b);
        const word = [[a, b], ...transposition(route)], ring = [...tour(route), [b, a]];
        const words = [0, 1].map(clockWord => {
          const stocks = new Map(cycle.map(owner => [BigInt(owner), base[owner]])), flux = [];
          stocks.set(BigInt(double), clockWord ? STOCK.up : STOCK.down);
          stocks.set(BigInt(vacancy), clockWord ? STOCK.down : STOCK.up);
          for (const [x, y] of ring) {
            const key = Math.min(x, y) + ',' + Math.max(x, y), strict = drawn.get(key);
            if (key === p + ',' + q ? clockWord : strict?.[2]) flux.push([strict[0], strict[1], rational(3)]);
          }
          const field = new ElectricField(ring, [], flux), prior = new Map(stocks), start = field.read(p, q);
          for (const [x, y] of word) field.compare(kernel, 'exchange', stocks, x, y, 0);
          assert.ok([...prior].every(([owner, stock]) => stocks.get(owner) === stock), 'every stock of the face returns');
          return {stocks, field, change: Number(field.read(p, q).n) - Number(start.n)};
        });
        const labels = [base[a], base[b]], difference = chargeOf(labels[0]) - chargeOf(labels[1]);
        const sense = route.indexOf(p) < route.indexOf(q) ? 1 : -1; // the route passes the clock seam from p to q or back
        assert.ok(words[0].change === words[1].change && words[0].change === sense * difference);
        for (const end of [0, 1]) {
          const {owner, peer, orientation} = mountedBirth(one, end);
          const read = words.map(w => [w.stocks.get(BigInt(owner)), w.stocks.get(BigInt(peer)), Number(w.field.read(owner, peer).n)]);
          assert.deepEqual(compiled(orientation, read[0][2]).map(label => [...label]), read, 'transported words are the compiled code');
          tally.mount_checks++;
        }
        tally.returns++;
        if (difference) tally.unequal_charges++;
        tally.link_changes_thirds.add(words[0].change);
        rows.push([level, p, q, a, b, size, ...labels, words[0].change]);
      }
    }
  }
  rows.sort((x, y) => { for (let i = 0; i < x.length; i++) if (x[i] !== y[i]) return x[i] - y[i]; return 0; });
  // One line per return: level, the two clock owners, the two exchanged owners, face size, their stocks, the change read by the smaller clock owner.
  return {...tally, distinct_faces: distinct.size, link_changes_thirds: [...tally.link_changes_thirds].sort((x, y) => x - y),
    rows_sha256: sha256(rows.map(row => row.join(',')).join('\n'))};
}
const spheres = [1, 2, 3, 4].map(census);
assert.deepEqual(spheres.map(s => [s.births_with_a_face, s.returns, s.mount_checks]), [[2, 5, 10], [16, 63, 126], [44, 166, 332], [181, 735, 1470]]);

// ---- records ------------------------------------------------------------------------------------
const order = rows => rows.sort((a, b) => a.id < b.id ? -1 : a.id > b.id ? 1 : 0);
const records = {
  'source-map.json': {schema: 'oph.row27.source_written_clock.source_map.v1', collider: COLLIDER, inputs_sha256: INPUTS,
    release: run.release, run: run.run, seed: run.seed, level2_manifest_sha256: sha256(runBytes),
    birth: {index: 0, owners: birth.owners, slots: birth.slots, loads: birth.loads, rank: birth.rank},
    booked_gateway: {owners: GATEWAY, archived_idle_exchange_read_by_owner_64: {outward_after_exchange: -1, outward_after_inverse: 0}},
    clock_face: CLOCK_FACE, other_face: OTHER_FACE, enrolled_seams: seams.length, strict_seams: strictSeams.length,
    archived_cohort_check: {shot: 0, owners: OWNERS, fields_equal_to_the_camera: archivedFields},
    first_shot_of_each_charge_difference: Object.fromEntries([...classes].sort((x, y) => x[0] - y[0])),
    reference_clock_archive: {ends_matched: archivedPanels, archived_panels: archivedCohorts.size,
      largest_probability_difference: archiveDifference <= 1e-12 ? '<=1e-12' : String(archiveDifference)},
    link_energy: 'sum over enrolled seams of E^2/18, E in charge thirds', arms: sourceMap, declared_face_steps: fieldSteps,
    census: {shot: 0, spheres}},
  'observations.json': {schema: 'oph.row27.source_written_clock.observations.v1', probability_allowance: ALLOWANCE, cohorts: order(observations)},
  'scoring.json': {schema: 'oph.row27.source_written_clock.scoring.v1', salt: SALT, cohorts: order(scoring)},
  'branches.json': {schema: 'oph.row27.source_written_clock.branches.v1', outcomes: [0, 1, 'refused'], cohorts: order(branchRecords)},
};
// Probabilities are compared to 1e-12 across engines; every other entry is exact.
function close(stored, fresh, path) {
  if (typeof fresh === 'number') {
    const exact = Number.isInteger(fresh) && Number.isInteger(stored);
    assert.ok(typeof stored === 'number' && Math.abs(stored - fresh) <= (exact ? 0 : 1e-12), path);
  } else if (fresh && typeof fresh === 'object') {
    assert.equal(Array.isArray(stored), Array.isArray(fresh), path);
    assert.deepEqual(Object.keys(stored), Object.keys(fresh), path);
    for (const key of Object.keys(fresh)) close(stored[key], fresh[key], path + '/' + key);
  } else assert.equal(stored, fresh, path);
}
for (const [name, data] of Object.entries(records)) {
  const path = resolve(here, name);
  if (mode === '--write') writeFileSync(path, JSON.stringify(data, null, 1) + '\n');
  else close(JSON.parse(readFileSync(path, 'utf8')), JSON.parse(JSON.stringify(data)), name);
}
console.log(`${mode === '--write' ? 'Wrote' : 'Verified'} ${sourceMap.length} source arms, ${observations.length} clock panels, ` +
  `${archivedPanels} ends against ${archivedCohorts.size} panels of the reference-clock archive and ` +
  `${spheres.reduce((sum, s) => sum + s.returns, 0)} census returns.`);
