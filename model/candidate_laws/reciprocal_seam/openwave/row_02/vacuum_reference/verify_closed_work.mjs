// Compare the work directions of every native two-stock term in the LDC player.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const release = '20261203-electric-seams-v1';
const run = 'level202-r3000';
const assets = resolve(process.argv[2] ?? '../large-defect-collider', 'docs/LSS');
const archive = process.argv[3] ??
  `/Volumes/My Passport/OPH Universes/Reciprocal Seam/${release}/observations`;
const sha256 = bytes => createHash('sha256').update(bytes).digest('hex');
const manifest = readFileSync(resolve(archive, run, 'manifest.json'));
const camera = readFileSync(resolve(assets, 'data/player-electric/face.json'));
const wasm = readFileSync(resolve(assets, 'engine/lss.wasm'));
assert.equal(sha256(manifest), '4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47');
assert.equal(sha256(camera), 'b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4');
assert.equal(sha256(wasm), 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const packet = JSON.parse(camera);
assert.equal(JSON.parse(manifest).release, release);
assert.equal(packet.release, release);
assert.equal(packet.run, run);

const [source, partner] = [1597173417, 1597173422];
const rows = new Map(packet.nodes.map(row => [row[0], row]));
for (const [owner, peer] of [[source, partner], [partner, source]]) {
  const row = rows.get(owner);
  const slot = row[4].indexOf(peer);
  assert.notEqual(slot, -1);
  const reverse = row[5][slot];
  assert.equal(rows.get(peer)[4][reverse], owner);
  assert.equal(rows.get(peer)[5][reverse], slot);
  assert.equal(row[7][slot], 20);
  assert.equal(row[6][slot] >> 4, 1);
  assert.equal(row[8][slot], owner === source ? -3 : 3);
}

const { ElectricField, rational, materialTerms, showFraction } =
  await import(pathToFileURL(resolve(assets, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const fieldInputs = [rational(-11), rational(-2, 3), rational(0), rational(4, 3), rational(19)];

const load = [0, 1, 1, 1, 1, 1, 2];
const weakCount = [0, 0, 0, 0, 1, 1, 2];
const chargeThirds = [0, 1, 1, 1, 0, -3, -3];
const birthDirection = [-1, 0, 0, 0, 1, 1, -1];
const noChange = Array(load.length).fill(0);
// Use integer thirds of an arbitrary energy unit throughout the audit.
const initialLedger = [0, 12, 12, 12, 6, 15, 27];
const alternateLedger = initialLedger.map((value, i) => value + 3 * load[i] + 2 * chargeThirds[i]);
const weakShiftLedger = initialLedger.map((value, i) => value + 3 * weakCount[i]);
const chargeShiftLedger = initialLedger.map((value, i) => value + chargeThirds[i]);
const dot = (a, b) => a.reduce((sum, value, i) => sum + value * b[i], 0);

const comparisons = {};
let rankWitness = false;
for (const operation of ['repair', 'exchange', 'withhold']) {
  comparisons[operation] = 0;
  for (let left = 0; left < load.length; left++) {
    for (let right = 0; right < load.length; right++) {
      for (const [branch, term] of materialTerms(kernel, operation, left, right).entries()) {
        const delta = noChange.slice();
        delta[left] -= 1;
        delta[right] -= 1;
        delta[term.left] += 1;
        delta[term.right] += 1;
        // A nonzero row is always the same formation direction.
        const strict = operation === 'repair' && ((left === 0 && right === 6) || (left === 6 && right === 0));
        assert.deepEqual(delta, strict ? birthDirection : noChange);
        rankWitness ||= strict;
        for (const inventory of [load, weakCount, chargeThirds]) assert.equal(dot(delta, inventory), 0);
        for (const alternative of [alternateLedger, weakShiftLedger, chargeShiftLedger]) {
          assert.equal(dot(delta, alternative), dot(delta, initialLedger));
        }
        for (const flux of fieldInputs) {
          const field = new ElectricField([[source, partner]], [], [[source, partner, flux]]);
          const stocks = new Map([[BigInt(source), left], [BigInt(partner), right]]);
          const reading = field.compare(kernel, operation, stocks, source, partner, branch);
          const moved = BigInt(chargeThirds[term.left] - chargeThirds[left]);
          const expected = rational(flux.n + flux.d * moved, flux.d);
          assert.equal(showFraction(reading.outward), showFraction(expected));
          assert.equal(showFraction(reading.peer), showFraction(rational(-expected.n, expected.d)));
          comparisons[operation]++;
        }
      }
    }
  }
}
assert.ok(rankWitness);
assert.deepEqual(comparisons, { repair: 275, exchange: 245, withhold: 245 });

function ledgerReadings(energy) {
  return {
    vacant: energy[0] / 3,
    double: energy[6] / 3,
    formationWork: -dot(birthDirection, energy) / 3,
    neutralAboveVacant: (energy[4] - energy[0]) / 3,
    chargedAboveNeutral: (energy[5] - energy[4]) / 3,
    chargedAboveVacant: (energy[5] - energy[0]) / 3,
  };
}

const reference = ledgerReadings(initialLedger);
const compensation = ledgerReadings(alternateLedger);
const weakShift = ledgerReadings(weakShiftLedger);
const chargeShift = ledgerReadings(chargeShiftLedger);
assert.deepEqual([reference.vacant, reference.double, reference.formationWork], [0, 9, 2]);
assert.deepEqual([compensation.vacant, compensation.double, compensation.formationWork], [0, 9, 2]);
assert.deepEqual([reference.neutralAboveVacant, reference.chargedAboveNeutral, reference.chargedAboveVacant], [2, 3, 5]);
assert.deepEqual([compensation.neutralAboveVacant, compensation.chargedAboveNeutral, compensation.chargedAboveVacant], [3, 1, 4]);
assert.equal(weakShift.neutralAboveVacant - reference.neutralAboveVacant, 1);
assert.equal(weakShift.chargedAboveNeutral, reference.chargedAboveNeutral);
assert.equal(chargeShift.neutralAboveVacant, reference.neutralAboveVacant);
assert.equal(chargeShift.chargedAboveNeutral - reference.chargedAboveNeutral, -1);

const receipt = JSON.parse(readFileSync(new URL('./direct-work.json', import.meta.url)));
assert.equal(receipt.release, release);
assert.equal(receipt.run, run);
assert.equal(receipt.cameraSha, sha256(camera));
const { chart, stockWordOrder } = receipt;
assert.deepEqual([chart.source, chart.partner], [source, partner]);
assert.deepEqual([chart.rim[0], chart.rim[1], chart.rim.at(-1)], [source, chart.receiver, chart.parking]);
assert.deepEqual(chart.referenceTree.slice(0, 2), [source, partner]);
assert.deepEqual(stockWordOrder, [...new Set([...chart.rim, ...chart.referenceTree])]);
const rim = chart.rim.map((owner, i) => [owner, chart.rim[(i + 1) % chart.rim.length]]);
const tree = chart.referenceTree.slice(0, -1).map((owner, i) => [owner, chart.referenceTree[i + 1]]);
const seams = [...rim, ...tree];
for (const [owner, peer] of seams) {
  const row = rows.get(owner);
  const slot = row[4].indexOf(peer);
  assert.notEqual(slot, -1);
  assert.notEqual(row[6][slot] >> 4, 3);
  const reverse = row[5][slot];
  assert.equal(rows.get(peer)[4][reverse], owner);
  assert.equal(rows.get(peer)[5][reverse], slot);
}

function integerThirds(word) {
  assert.equal(word.d, 1n);
  return word.n;
}

function fieldEnergyNumerator(field, magnetic) {
  const electric = seams.map(edge => integerThirds(field.read(...edge)));
  const curl = electric.slice(0, rim.length).reduce((sum, value) => sum + value, 0n);
  const squares = electric.reduce((sum, value) => sum + value * value, magnetic * magnetic);
  // Thirds of e and step size 1/3 give the common energy denominator 54.
  return 3n * squares - magnetic * curl;
}

const cases = ['blank', 'neutral_delivery', 'charged_delivery', 'lower_to_upper'];
const expectedPanels = [-1, 0, 1].flatMap(circulation =>
  [0, 1].flatMap(coin => cases.map(stroke => [circulation, coin, stroke])));
assert.deepEqual(receipt.panels.map(({ circulation, coin, stroke }) => [circulation, coin, stroke]), expectedPanels);
for (const panel of receipt.panels) {
  const initial = [
    ...rim.map(edge => [...edge, rational(3 * panel.circulation)]),
    ...tree.map((edge, i) => [...edge, rational([0, -3, -2, -1][i])]),
  ];
  const field = new ElectricField(seams, [chart.rim], initial);
  const stocks = new Map(stockWordOrder.map(owner => [BigInt(owner), 0]));
  stocks.set(BigInt(partner), 6);
  chart.referenceTree.slice(2).forEach((owner, i) => stocks.set(BigInt(owner), i + 1));
  const receiver = BigInt(chart.receiver);
  const gauss = () => {
    for (const [owner, stock] of stocks) {
      assert.equal(showFraction(field.enclosed([owner])), String(chargeThirds[stock]));
    }
  };
  const read = () => ({
    receiverStock: stocks.get(receiver),
    receiverChargeThirds: showFraction(field.enclosed([receiver])),
    stockWord: Array.from(stocks.values()),
    electricThirds: seams.map(edge => showFraction(field.read(...edge))),
  });
  const exchange = ([a, b]) => {
    assert.equal(field.compare(kernel, 'exchange', stocks, a, b, 0).term.amplitudeHalves, 2);
    gauss();
  };
  gauss();
  const charged = panel.stroke === 'charged_delivery' || panel.stroke === 'lower_to_upper';
  const birth = materialTerms(kernel, 'repair', 0, 6).findIndex(term =>
    term.coin === panel.coin && term.left === (charged ? 5 : 4));
  assert.equal(Math.abs(field.compare(kernel, 'repair', stocks, source, partner, birth).term.amplitudeHalves), 1);
  gauss();
  const beforePulse = fieldEnergyNumerator(field, 0n);
  field.step(rational(1, 3));
  const magnetic = integerThirds(field.faces.get(chart.rim.join(',')).magnetic);
  assert.equal(fieldEnergyNumerator(field, magnetic), beforePulse);
  assert.equal(showFraction(rational(magnetic, 3n)), panel.referenceMagneticInE);
  if (panel.stroke === 'blank') exchange([source, chart.parking]);
  const delivery = [source, chart.receiver];
  let schedule = [delivery];
  if (panel.stroke === 'lower_to_upper') {
    exchange(delivery);
    schedule = [[chart.receiver, source], [source, partner], delivery];
  }
  assert.deepEqual(schedule, panel.bookings);
  const beforeReading = read();
  assert.deepEqual(beforeReading, panel.before);
  const before = fieldEnergyNumerator(field, magnetic);
  for (const booking of schedule) exchange(booking);
  const after = fieldEnergyNumerator(field, magnetic);
  const afterReading = read();
  assert.deepEqual(afterReading, panel.after);
  const allocations = [initialLedger, alternateLedger].map(ledger => {
    const local = ledger[afterReading.receiverStock] - ledger[beforeReading.receiverStock];
    const total = afterReading.stockWord.reduce((sum, stock, i) =>
      sum + ledger[stock] - ledger[beforeReading.stockWord[i]], 0);
    assert.equal(total, 0);
    return {
      receiverChange: showFraction(rational(local, 3)),
      otherMaterialChange: showFraction(rational(total - local, 3)),
    };
  });
  assert.deepEqual(allocations, panel.countermodelLedgers);
  // Restore by applying the same self-inverse exchanges in reverse order.
  for (const booking of schedule.slice().reverse()) exchange(booking);
  assert.deepEqual(read(), panel.before);
  const reversed = fieldEnergyNumerator(field, magnetic);
  assert.equal(reversed, before);
  assert.equal(showFraction(rational(after - before, 54n)), panel.fieldChange);
  assert.equal(showFraction(rational(reversed - after, 54n)), panel.inverseFieldChange);
  assert.equal(panel.restored, true);
}

console.log(JSON.stringify({
  release, run, manifestSha256: sha256(manifest), formationOwners: [source, partner],
  comparisons, additivePopulationWorkRank: 1,
  exactMatchedStrokes: receipt.panels.length,
  ledgerReadingsInArbitraryUnits: { reference, compensation, weakShift, chargeShift },
}, null, 2));
