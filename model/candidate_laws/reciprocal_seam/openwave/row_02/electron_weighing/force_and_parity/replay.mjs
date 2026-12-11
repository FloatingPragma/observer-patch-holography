// Two independent readouts on copies of an enrolled, electrically dressed pair.
import assert from 'node:assert/strict';
import {createCipheriv, createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const root = resolve(process.argv[2], 'docs/LSS');
const bytes = readFileSync(resolve(root, 'engine/lss.wasm'));
const fieldPath = resolve(root, 'electric-field.js');
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
assert.equal(kernel.coherent_abi_version(), 1);
const {ElectricField, materialTerms, rational} = await import(pathToFileURL(fieldPath));
const digest = value => createHash('sha256').update(value).digest('hex');
const {edges, baseline, loop} = JSON.parse(readFileSync(0, 'utf8'));
const endpoints = [...new Set(edges.flat())];

function contact(turns) {
  const field = new ElectricField(edges, [], edges.map(([a,b], i) =>
    [a, b, rational(baseline[i] + turns * loop[i])]));
  const stocks = new Map(endpoints.map(owner => [BigInt(owner), 0]));
  stocks.set(10n, 5);
  stocks.set(11n, 4);
  [75n, 76n, 77n].forEach((owner, i) => stocks.set(owner, 1 + i));
  function verifyGauss() {
    for (const [site, stock] of stocks) {
      assert.deepEqual(field.enclosed([site]), rational(kernel.electric_charge_thirds(stock)));
    }
  }
  verifyGauss();
  const receipt = field.compare(kernel, 'exchange', stocks, 10, 13, 0);
  verifyGauss();
  assert.deepEqual(receipt.before, [5,0]);
  assert.deepEqual([receipt.term.left, receipt.term.right, receipt.term.amplitudeHalves,
                    receipt.term.changeThirds], [0,5,2,3]);
  assert.deepEqual(receipt.peer, rational(-receipt.outward.n));
  const back = field.compare(kernel, 'exchange', stocks, 13, 10, 0);
  assert.deepEqual(back.peer, receipt.prior);
  // Park the charge at its sibling's address and run the neutral hand on the same contact.
  field.compare(kernel, 'exchange', stocks, 10, 11, 0);
  const neutral = field.compare(kernel, 'exchange', stocks, 10, 13, 0);
  assert.deepEqual(neutral.before, [4,0]);
  assert.deepEqual([neutral.term.amplitudeHalves, neutral.term.changeThirds], [2,0]);
  verifyGauss();
  const returnedNeutral = field.compare(kernel, 'exchange', stocks, 13, 10, 0);
  assert.deepEqual([returnedNeutral.term.left, returnedNeutral.term.right,
                    returnedNeutral.term.amplitudeHalves, returnedNeutral.term.changeThirds], [0,4,2,0]);
  verifyGauss();
  const before = Number(receipt.prior.n), after = Number(receipt.outward.n);
  // Two electric actions of f²/36 per exchange action, as in the Level 1 survey.
  return {before, after, detuning: (after**2 - before**2) / 18};
}

// Exact exchange and electric substeps on the two verified joint words.
// The WASM ABI takes complex 2x2 matrices in interleaved row-major order.
const rotateX = a => [Math.cos(a),0, 0,Math.sin(a), 0,Math.sin(a), Math.cos(a),0];
const phaseB = a => [1,0, 0,0, 0,0, Math.cos(a),Math.sin(a)];
const initial = [1,0, 0,0, 0,0, 0,0];
const receive = [0,0, 0,0, 0,0, 1,0];
const odd = [.5,0, -.5,0, -.5,0, .5,0];
const yPlus = [.5,0, 0,-.5, 0,.5, .5,0];
function sequence(tape, state) {
  assert.equal(kernel.coherent_pair_reserve(1), 0);
  assert.equal(kernel.coherent_pair_sequence_reserve(tape.length), 0);
  new Float64Array(kernel.memory.buffer, kernel.coherent_pair_input_ptr(), 8).set(state);
  const buffer = new Float64Array(kernel.memory.buffer, kernel.coherent_pair_sequence_ptr(), 8*tape.length);
  tape.forEach((op,i) => buffer.set(op, 8*i));
  assert.equal(kernel.coherent_pair_sequence_apply(), 0);
  return new Float64Array(kernel.memory.buffer, kernel.coherent_pair_output_ptr(), 8).slice();
}
function probability(projector, state) {
  const result = sequence([projector], state);
  return result[0] + result[6];
}
const shots = 2**19;
function count(label, p) {
  assert.ok(p >= -1e-12 && p <= 1 + 1e-12);
  const key = createHash('sha256').update('oph/force-and-parity/1/' + label).digest();
  const stream = createCipheriv('aes-256-ctr', key, Buffer.alloc(16));
  const random = stream.update(Buffer.alloc(4*shots));
  let hits = 0;
  for (let i=0; i<shots; i++) hits += random.readUInt32LE(4*i) / 2**32 < p;
  return hits;
}

const preparations = {
  even: sequence([rotateX(Math.PI/4), phaseB(-Math.PI/2)], initial),
  odd: sequence([rotateX(Math.PI/4), phaseB(Math.PI/2)], initial),
};
assert.ok(probability(odd, preparations.even) < 1e-14);
assert.ok(Math.abs(probability(odd, preparations.odd)-1) < 1e-14);
// Randomizing the relative phase leaves exactly the measured 50/50 position law.
preparations.mixed = preparations.even.map((v,i) => (v + preparations.odd[i])/2);
const births = materialTerms(kernel, 'repair', 6, 0);
assert.equal(births.filter(t => t.left === 5 && t.right === 4)
                  .reduce((sum,t) => sum + (t.amplitudeHalves/2)**2, 0), .5);

const h = 1/256, panels = [];
// Independent neutral and electric-only hands. Each pair of binary analyzers
// reads cosine and sine on separate copies, including through phase wrapping.
const hands = {};
for (const [hand, detuning] of [['neutral', 0], ['field', contact(0).detuning],
                                ['strong_field', contact(3).detuning]]) {
  hands[hand] = [];
  for (let bookings=1; bookings<=256; bookings*=2) {
    const neutral = hand === 'neutral';
    const op = neutral ? rotateX(h/2) : phaseB(-detuning*h);
    const state = sequence(Array(bookings).fill(op), neutral ? initial : preparations.even);
    // P(site 10) and P(even) read (1+cos θ)/2 on their respective hands.
    const c = 1-probability(neutral ? receive : odd, state);
    const y = probability(yPlus, state);
    const s = neutral ? y : 1-y;
    hands[hand].push({bookings, cosine: count(hand+'/'+bookings+'/c', c),
                     sine: count(hand+'/'+bookings+'/s', s)});
  }
}
for (const [name, turns, gain, prep] of [
  ['ordinary', [0,-3], 1, 'even'], ['larger_force', [3,-6], 1, 'even'],
  ['half_exchange', [0,-3], .5, 'even'], ['upper', [0,-3], 1, 'odd'],
  ['scrambled', [0,-3], 1, 'mixed'],
]) {
  const contacts = turns.map(contact);
  assert.equal(contacts[0].detuning, -contacts[1].detuning);
  for (const bookings of [384, 640]) {
    const readings = contacts.map(({before, after, detuning}) => {
      const halfExchange = rotateX(gain*h/4);
      const slice = [halfExchange, phaseB(-detuning*h), halfExchange];
      const state = sequence(Array.from({length: bookings}, () => slice).flat(), preparations[prep]);
      assert.ok(Math.abs(state[0] + state[6] - 1) < 1e-10);
      const label = [name, bookings, before].join('/');
      return {flux: [before, after], arrivals: count(label+'/arrive', probability(receive,state)),
              odd: count(label+'/parity', probability(odd,state))};
    });
    panels.push({name, bookings, readings});
  }
}
console.log(JSON.stringify({wasm_sha256: digest(bytes), field_reader_sha256:
  digest(readFileSync(fieldPath, 'utf8').replaceAll('\r\n','\n')), owners: [10,13],
  face: 8, shots_per_detector: shots, hands, panels}));
