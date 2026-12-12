// Sharp material and electric comparisons on the registered Level 202 three-face wiring.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {colliderRevision} from '../collider-revision.mjs';

const [checkout, mode] = process.argv.slice(2);
assert.ok(checkout && ['--verify', '--write'].includes(mode), 'Usage: node measure.mjs COLLIDER --verify|--write');
const revision = colliderRevision(checkout);
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const readText = path => readFileSync(path, 'utf8').replaceAll('\r\n', '\n');
const runtime = pathToFileURL(resolve(checkout, 'docs/LSS') + '/');
const reader = new URL('electric-field.js', runtime);
const wasm = readFileSync(new URL('engine/lss.wasm', runtime));
const wiringText = readText(new URL('../../../row_30/collective-wiring.json', import.meta.url));
const hashes = {wasm: sha(wasm), electric_reader: sha(readText(reader)), wiring: sha(wiringText)};
assert.deepEqual(hashes, {
  wasm: '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916',
  electric_reader: '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6',
  wiring: '9ad23f0c879985a8aa91f055557dd4c89b409ddb6d7d7e64e92da3f6095367d0',
});
const {instance: {exports: kernel}} = await WebAssembly.instantiate(wasm);
const {ElectricField, materialTerms, rational, showFraction} = await import(reader);
const chart = JSON.parse(wiringText);
const edges = chart.edges.map(({a,b}) => [a,b]);
const [sourceFace, bridge, pulseFace] = chart.faces;
const [join, peer, home, right, fourth, fifth] = sourceFace;
const colours = pulseFace.slice(2,5);
const pairs = path => path.slice(1).map((next, i) => [path[i], next]);
const drain = [join, bridge[5], bridge[4], bridge[3], ...colours];
assert.deepEqual([home, peer, chart.source.rank, chart.source.receipts],
                 [chart.source.a, chart.source.b, 49, [24,18]]);
const chargedPreparation = [
  ...pairs([peer, home, right, fourth, fifth, join]).map(([a,b]) => [a,b,rational(-3,2)]),
  [peer, join, rational(-3,2)],
  ...pairs(drain).map(([a,b], i) => [a,b,rational(i < 4 ? -3 : i-6)]),
];

function readLocal(field, stocks) {
  const labels = [home, peer].map(a => stocks.get(BigInt(a)));
  const loads = labels.map(label => label === 6 ? 2 : Number(label !== 0));
  const charges = [home, peer].map((a,i) => {
    const charge = field.enclosed([a]);
    assert.deepEqual(charge, rational(kernel.electric_charge_thirds(labels[i])));
    return showFraction(charge);
  });
  const forward = field.read(home, peer), backward = field.read(peer, home);
  assert.deepEqual(backward, rational(-forward.n,forward.d));
  return {outward_thirds: showFraction(forward), peer_outward_thirds: showFraction(backward),
          sharp_loads: loads, charges_thirds: charges};
}

function prepare(loaded, pulse) {
  const stocks = new Map([...new Set(edges.flat())].map(a => [BigInt(a), 0]));
  if (loaded) {
    stocks.set(BigInt(peer), 6);
    colours.forEach((a,i) => stocks.set(BigInt(a), i+1));
  }
  const field = new ElectricField(edges, chart.faces, loaded ? chargedPreparation : []);
  let circulation = rational(0);
  for (const [a,b] of pairs([...pulseFace, pulseFace[0]])) {
    const prior = field.read(a,b);
    field.write(a,b,rational(prior.n + BigInt(pulse)*prior.d, prior.d));
    const flux = field.read(a,b);
    assert.deepEqual(field.read(b,a), rational(-flux.n,flux.d));
    circulation = rational(circulation.n*flux.d + flux.n*circulation.d, circulation.d*flux.d);
  }
  const history = [readLocal(field, stocks).outward_thirds];
  for (let mark=0; mark<5; mark++) {
    field.step();
    history.push(readLocal(field, stocks).outward_thirds);
  }
  for (const [address,label] of stocks)
    assert.deepEqual(field.enclosed([address]), rational(kernel.electric_charge_thirds(label)));
  return {field, stocks, history, circulation: showFraction(circulation)};
}

function assay(loaded, pulse, operation) {
  const terms = materialTerms(kernel, operation, 0, loaded ? 6 : 0);
  let chargeAtHome = 0, chargeAtEither = 0;
  let before, history, circulation;
  const outcomes = terms.map((term,index) => {
    const trial = prepare(loaded, pulse);
    const {field, stocks} = trial;
    history = trial.history;
    circulation = trial.circulation;
    before = readLocal(field, stocks);
    const record = field.compare(kernel,operation,stocks,home,peer,index);
    assert.deepEqual(record.term,term);
    assert.deepEqual(record.before,[0,loaded ? 6 : 0]);
    const after = readLocal(field, stocks);
    const weight = term.amplitudeHalves ** 2;
    const output = [Number(stocks.get(BigInt(home))), Number(stocks.get(BigInt(peer)))];
    const lower = after.sharp_loads.map((load,i) => load === 1 && after.charges_thirds[i] === '-3');
    assert.deepEqual(lower,output.map(label => label === 5));
    if (lower[0]) chargeAtHome += weight;
    if (lower.includes(true)) chargeAtEither += weight;
    return {output, coin: term.coin, collar: term.collar, amplitude_halves: term.amplitudeHalves,
            transfer_thirds: term.changeThirds, after};
  });
  assert.equal(terms.reduce((s,t) => s+t.amplitudeHalves**2, 0), 4);
  return {initial_driven_face_circulation_thirds: circulation,
          home_outward_thirds_by_field_mark: history, before, outcomes,
          lower_at_home: chargeAtHome/4, lower_at_either_endpoint: chargeAtEither/4};
}

function checkConservation() {
  const weak = [0,0,0,0,1,1,2], colour = [0,1,1,1,0,0,0];
  const checked = {};
  for (const operation of ['repair','exchange','withhold']) {
    let count = 0;
    for (let a=0; a<7; a++) for (let b=0; b<7; b++) {
      const terms = materialTerms(kernel,operation,a,b);
      for (const term of terms) {
        for (const n of [weak,colour]) assert.equal(n[a]+n[b],n[term.left]+n[term.right]);
        count++;
      }
    }
    checked[operation] = count;
  }
  return checked;
}

const panels = [-10000,0,10000].map(pulse => ({
  added_flux_per_seam_thirds: pulse, empty: assay(false,pulse,'repair'),
  supplied_double: assay(true,pulse,'repair'), repair_withheld: assay(true,pulse,'withhold'),
}));
const receipt = {
  run: chart.run, release: '20261203-electric-seams-v1', manifest_sha256: chart.manifestSHA256,
  collider_commit: revision, sha256: hashes, birth_offsets: [home,peer], booking_rank: chart.source.rank,
  compensation_offsets: colours, driven_face: pulseFace,
  nonzero_native_terms: checkConservation(), panels,
};
const out = new URL('readings.json', import.meta.url);
if (mode === '--write') writeFileSync(out, JSON.stringify(receipt, null, 2)+'\n');
else assert.deepEqual(JSON.parse(readText(out)), receipt);
console.log(JSON.stringify(panels.map(({added_flux_per_seam_thirds,empty,supplied_double}) =>
  [added_flux_per_seam_thirds,empty.before.outward_thirds,empty.lower_at_either_endpoint,supplied_double.lower_at_either_endpoint])));
