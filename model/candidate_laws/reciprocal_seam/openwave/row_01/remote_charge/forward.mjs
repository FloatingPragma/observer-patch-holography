// Compare the archived transfer to exact rational launches in the Collider.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const engine = pathToFileURL(resolve(process.argv[2], 'docs/LSS') + '/');
function checked(file, expected) {
  const body = readFileSync(new URL(file, engine));
  assert.equal(createHash('sha256').update(body).digest('hex'), expected, file);
  return body;
}
const wasm = checked('engine/lss.wasm', '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js', '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
checked('native-settlement.js', '7bd692b9b90cf0adfe6db1a13e312921e8e8742a1aa9a33de92792a05780b56c');
checked('native-preparation.js', 'f9237f597def927d38e59119106f3dc833ffd17a07743161613564a35e65fed6');
checked('sphere-frame.js', '4a71efb45a73dc566d33c6e50009900f95ee7dc16f7dbeee9fe1f661f537efb0');
checked('whole-sphere.js', '6dc15e5caa1d1525ed6de7e2e799b5001f9644f5be9f472c3cc607380afe34c3');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, rational, showFraction, materialTerms} = await import(new URL('electric-field.js', engine));
const {nativeRegion, settle} = await import(new URL('native-settlement.js', engine));
const data = JSON.parse(readFileSync(new URL('../../experiments/native_record_provenance/windows.json', import.meta.url)));
const edges = data.field_edges.map(row => row.slice(0,2));
const strict = data.field_edges.filter(row => (row[4] >> 4) === 1);

// Raw rows are [material left, right, coin, collar, twice amplitude, current at former vacancy].
function branches(vacantLeft) {
  return materialTerms(kernel, 'repair', vacantLeft ? 0 : 6, vacantLeft ? 6 : 0).map(t =>
    [t.left, t.right, t.coin, t.collar, t.amplitudeHalves, (vacantLeft ? 1 : -1) * t.changeThirds]);
}
const small = nativeRegion({level:1, seed:2026120113});
const settlement = settle(small);
const level1 = [];
for (const [i, word] of settlement.words.entries()) {
  if (word !== 24) continue;
  const a = Math.floor(i/3), b = small.peers[i], j = 3*b + small.back[i];
  assert.equal(settlement.words[j],18);
  assert.equal(settlement.load[a],1);
  assert.equal(settlement.load[b],1);
  const outcomes = [];
  for (const k of [0, 1, 2, 3]) {
    const stocks = new Map([[BigInt(a),0],[BigInt(b),6]]);
    const link = new ElectricField([[a,b]]);
    const result = link.compare(kernel,'repair',stocks,a,b,k);
    assert.equal(result.outward.n + result.peer.n,0n);
    assert.deepEqual([result.term.left,result.term.right],branches(true)[k].slice(0,2));
    outcomes.push(Number(result.outward.n));
  }
  level1.push({a,b,outcomes});
}
assert.equal(level1.length, settlement.strict);
const launches = strict.map(([a,b,,,left,,delta,peer]) => {
  assert.equal(delta + peer, 0);
  const vacancyFirst = (left & 3) === 0;
  const found = branches(vacancyFirst).filter(b => b[5] === (vacancyFirst ? delta : -delta));
  assert.equal(found.length,2);
  assert.equal(found[0][0],found[1][0]);
  return [vacancyFirst ? a : b, vacancyFirst ? b : a, found[0][5]];
});

function signals(values, gradient = false) {
  const field = new ElectricField(edges, data.field_faces,
    launches.map(([v,d],k) => [v,d,values[k]]));
  if (gradient) {
    const origin = launches[2][0]; // add a gradient at one visible vacancy
    for (const [a,b] of edges) {
      const old = field.read(a,b);
      const diff = Number(a===origin)-Number(b===origin);
      field.write(a,b,rational(old.n + BigInt(diff)*old.d,old.d));
    }
    assert.notEqual(showFraction(field.read(launches[2][0],launches[2][1])), showFraction(values[2]));
  }
  const readings = [];
  for (let t=0; t<=12; ++t) {
    for (const [a,b] of data.field_receivers) {
      const x = field.read(a,b), y = field.read(b,a);
      assert.equal(x.n*y.d + y.n*x.d, 0n);
      readings.push(showFraction(rational(x.n*9n**BigInt(t),x.d)));
    }
    if (t<12) field.step();
  }
  return readings;
}
const original = launches.map(x => rational(x[2]));
const traces = {
  original:signals(original),
  halves:signals(launches.map(() => rational(-3,2))),
  offset:signals(launches.map(x => rational(2*x[2]+3,2))),
  small:signals(original.with(4, rational(-1,7))),
  hidden:signals(original.with(0, rational(-3,2))),
  gradient:signals(original,true),
};
assert.deepEqual(traces.original,data.r3000_signed_field_numerators.flat().map(String));
console.log(JSON.stringify({level1, strict_columns:[branches(true),branches(false)], traces}));
