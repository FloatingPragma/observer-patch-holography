// Read the two loop words on the registered material kernel. All these
// operations are terminal calibrations, with the free field step parked.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2], 'docs/LSS');
function checked(name, hash) {
  const bytes = readFileSync(resolve(base, name));
  assert.equal(createHash('sha256').update(bytes).digest('hex'), hash);
  return bytes;
}
const wasm = checked('engine/lss.wasm', '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js', '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, rational} = await import(pathToFileURL(resolve(base, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {faces, stocks} = JSON.parse(readFileSync(0, 'utf8'));
const edges = new Map();
function adjacent(path) { return path.slice(1).map((y,i) => [path[i], y]); }
function transposition(path) {
  const out = adjacent(path);
  return out.concat(out.slice(0,-1).reverse());
}
for (const f of faces) for (const e of adjacent([...f, f[0]])) {
  e.sort((x,y) => x-y);
  edges.set(e.join(','), e);
}
const settings = [
  [[996,664,688,644,968,1016],667,[[664,996],...transposition([999,998,665,667])]],
  [[665,667,664,996,999,998],666,[[667,666],...transposition([999,998,665])]],
];
const result = [];
for (const [j,[ring,outer,stage]] of settings.entries()) {
  const [first,inner] = ring;
  const arc = [[first,inner], ...transposition([...ring.slice(1),first])];
  const contact = [[inner,outer]];
  assert.deepEqual(ring.map(x => faces[j].indexOf(x)), j ? [2,1,0,5,4,3] : [1,0,5,4,3,2]);
  for (const colour of [1,2,3]) for (const parked of [false,true]) {
    const bank = new Map(Object.entries(stocks).map(([x,s]) => [BigInt(x), s === 1 ? colour : s]));
    const field = new ElectricField([...edges.values()],faces);
    function play(word) {
      for (const [x,y] of word) {
        const t = field.compare(kernel,'exchange',bank,BigInt(x),BigInt(y),0);
        assert.equal(t.term.amplitudeHalves,2);
        assert.deepEqual(t.peer,rational(-t.outward.n,t.outward.d));
      }
    }
    // Material order after the early or late choice. The field baseline
    // for this difference test is the opening of the terminal detector.
    if (j) {
      assert.equal(bank.get(664n),5);
      assert.equal(bank.get(667n),0);
      bank.set(664n,0);
      bank.set(667n,5);
    }
    const original = [...bank];
    play(stage);
    assert.deepEqual([first, inner, outer].map(x => bank.get(BigInt(x))), [5,colour,5]);
    const bridge = parked ? contact : [];
    play([...bridge, ...arc, ...bridge, ...stage.slice().reverse()]);
    assert.deepEqual([...bank],original);
    for (const [x,y] of edges.values()) {
      const i = ring.indexOf(x);
      const sign = i < 0 ? 0 : y === ring[(i+1)%6] ? 1 : y === ring[(i+5)%6] ? -1 : 0;
      assert.deepEqual(field.read(x,y),rational(parked ? 0 : 4*sign));
    }
  }
  result.push({inner,outer,ring,stage,turns:[4,0]});
}
console.log(JSON.stringify(result));
