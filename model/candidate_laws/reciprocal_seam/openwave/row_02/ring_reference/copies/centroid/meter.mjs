// Replay complete strict columns on two enrolled rings, with no later bookings.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const root = resolve(process.argv[2], 'docs/LSS');
function checked(path, sha) {
  const bytes = readFileSync(resolve(root, path));
  assert.equal(createHash('sha256').update(bytes).digest('hex'), sha);
  return bytes;
}
const wasm = checked('engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, materialTerms, rational:R, showFraction:show} =
  await import(pathToFileURL(resolve(root, 'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {faces,bridge,initial,settings} = JSON.parse(readFileSync(0,'utf8'));
const cycle = face => face.map((x,i) => [x,face[(i+1)%6]]);
const edges = [...faces.flatMap(cycle),bridge];

function run(shifts, branches) {
  const labels = new Map(), field = new ElectricField(edges, faces);
  const contacts = [];
  faces.forEach((face,f) => {
    const i = shifts[f] ?? 0;
    const order = face.slice(i).concat(face.slice(0,i));
    const stocks = face.map(x=>initial[x]);
    if (shifts[f] === null) stocks.splice(0,2,5,4);
    else contacts.push(order.slice(0,2));
    cycle(order).forEach(([x,y],j) => {
      labels.set(BigInt(x),stocks[j]);
      field.write(x,y,R([-3,-3,-1,1,3,3][j],2));
    });
  });
  function check() {
    for (const [x,s] of labels) assert.deepEqual(field.enclosed([x]),R([0,1,1,1,0,-3,-3][s]));
    return edges.filter(([x,y]) =>
      materialTerms(kernel,'repair',labels.get(BigInt(x)),labels.get(BigInt(y))).length===4);
  }
  assert.deepEqual(check(),contacts);
  const bits = contacts.map(([x,y],j) => {
    const {term,peer,outward} = field.compare(kernel,'repair',labels,x,y,branches[j]);
    assert.equal(Math.abs(term.amplitudeHalves),1);
    assert.deepEqual(peer,R(-outward.n,outward.d));
    assert.deepEqual([term.left,term.right],term.changeThirds ? [4,5] : [5,4]);
    return term.changeThirds/3;
  }).join('');
  const series = [];
  for (let n=0;n<4;n++) {
    assert.deepEqual(check(),[]);
    assert.equal(show(field.read(...bridge)),'0');
    series.push(faces.map(face=>cycle(face).map(([x,y])=>{
      const a = field.read(x,y);
      assert.deepEqual(field.read(y,x),R(-a.n,a.d));
      return show(a);
    })));
    if (n<3) field.step();
  }
  return {bits,series};
}

const all = settings.map(shifts => {
  const count = 4**shifts.filter(i=>i!==null).length;
  const outcomes = {};
  for (let k=0;k<count;k++) {
    const {bits,series} = run(shifts,[k%4,Math.floor(k/4)]);
    const row = outcomes[bits] ??= {series,multiplicity:0};
    assert.deepEqual(row.series,series);
    row.multiplicity++;
  }
  return outcomes;
});
console.log(JSON.stringify(all));
