// Query dressed exchange parity at the Row 18 birth, then after a neighbouring swap.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options: {
  packet: {type: 'string'}, 'ldc-root': {type: 'string'}, verify: {type: 'boolean'}
}});
if (!values.packet || !values['ldc-root']) throw new Error('Supply --packet PATH and --ldc-root PATH');
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const base = join(values.packet, 'row18_native_closure');
const witness = readFileSync(join(base, 'criteria/filtered-repair-native.json'));
const witnessHash = '045dbe5a750bacc9c195aaa9700f2aea43dfa9822c6a3358cd257919d1ab75d0';
assert.equal(sha(witness), witnessHash);
const packet = JSON.parse(witness);
const graphSource = readFileSync(join(base, 'double_binding/native-double-binding.json'));
assert.equal(sha(graphSource), packet.provenance.native_double_source_sha256);
const {edges} = JSON.parse(graphSource).geometry;
const engine = resolve(values['ldc-root'], 'docs/LSS');
const wasm = readFileSync(join(engine, 'engine/lss.wasm'));
assert.equal(sha(wasm), packet.provenance.wasm_sha256);
const wrapper = join(engine, 'electric-field.js');
assert.equal(sha(readFileSync(wrapper)), packet.provenance.electric_module_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {materialTerms} = await import(pathToFileURL(wrapper));
const a = 0, b = 7;
assert.deepEqual(packet.native_repair.edge, [a,b]);
function applyTerm(input, left, right, term) {
  const edge = edges.findIndex(([u,v]) => (u === left && v === right) || (v === left && u === right));
  assert.notEqual(edge, -1);
  assert.equal(input.flux.length, 92);
  const output = structuredClone(input);
  output.stocks[left] = term.left;
  output.stocks[right] = term.right;
  output.flux[edge] += (edges[edge][0] === left ? 1 : -1) * term.changeThirds;
  return output;
}
function exchange(input, left, right) {
  const terms = materialTerms(kernel, 'exchange', input.stocks[left], input.stocks[right]);
  assert.equal(terms.length, 1);
  assert.equal(terms[0].amplitudeHalves, 2);
  return applyTerm(input,left,right,terms[0]);
}
const label = ({stocks,flux,collars,fresh_service}) => JSON.stringify([stocks,flux,collars,fresh_service]);
const weights = records => new Map(records.map(t => [label(t),t.amplitude_integer]));

// Recreate all 96 daughter amplitudes from the packet's 24 source words.
const reconstructed = packet.source.raw_chi.terms.flatMap(row =>
  materialTerms(kernel, 'repair', row.stocks[a], row.stocks[b]).map(t => {
    assert.notEqual(t.coin, null);
    const next = applyTerm(row,a,b,t);
    const record = {edge:[a,b],coin:t.coin,orientation:t.collar};
    next.collars.push(record);
    next.fresh_service = {...record, birth:true};
    next.amplitude_integer *= t.amplitudeHalves;
    return next;
  }));
const daughter = packet.native_repair.raw_complete_output.terms;
assert.equal(reconstructed.length, 96);
assert.equal(weights(reconstructed).size, 96);
assert.deepEqual(weights(reconstructed), weights(daughter));
function read(records) {
  const byWord = weights(records);
  let norm = 0, overlap = 0;
  for (const t of records) {
    norm += t.amplitude_integer**2;
    overlap += t.amplitude_integer * (byWord.get(label(exchange(t,a,b))) ?? 0);
  }
  return {norm, odd: (norm-overlap)/(2*norm)};
}
const moved = daughter.map(t => exchange(t,0,1));
const restored = moved.map(t => exchange(t,0,1));
assert.deepEqual(weights(restored), weights(daughter));
const reversed = daughter.map(t => ({...t,amplitude_integer:(t.stocks[a] === 5 ? -1 : 1)*t.amplitude_integer}));
const sharp = [4,5].map(stock => read(daughter.filter(t => t.stocks[a] === stock)));
const unread = sharp.reduce((p,x) => p+x.norm*x.odd, 0)/read(daughter).norm;
const odds = {birth: read(daughter).odd, sign_reversed: read(reversed).odd,
  first_charge_unread: unread, after_swap_A0_A1_at_original_bond: read(moved).odd,
  after_inverse_swap: read(restored).odd};
assert.deepEqual(Object.values(odds), [1,0,0.5,0.25,1]);
const freshCoins = [0,1].map(coin => read(daughter.filter(t => t.fresh_service.coin === coin)).odd);
assert.deepEqual(freshCoins, [1,1]);
const followMoved = moved.map(t => exchange(exchange(exchange(t,0,1),a,b),0,1));
const w = weights(moved);
for (const t of followMoved) assert.equal(w.get(label(t)), -t.amplitude_integer);
const result = {row18_native_witness_sha256: witnessHash, wasm_sha256: sha(wasm),
  owners: packet.source.owners, birth_local_ports: [a,b], source_words: packet.source.raw_chi.terms.length,
  output_words: daughter.length, fields_per_word: edges.length, old_and_fresh_collars_retained: true,
  odd_probabilities: odds, immediate_odd_by_fresh_coin: freshCoins,
  odd_after_swap_if_reader_follows_the_transported_pair: 1,
  scope: "Dressed pair effect on the raw strict daughter of this Row 18 preparation. The other ports, all fields and every old and fresh collar stay in the comparison. A selective four-owner apparatus on the Row 18 geometry and the identity of the late physical particles remain untested."};
if (values.verify) {
  const stored = JSON.parse(readFileSync(new URL('row18-daughter.json', import.meta.url)));
  assert.deepEqual(result, stored);
}
console.log(JSON.stringify(result, null, 2));
