// Each run reads fresh local means from one pair of ordinary material columns.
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
  await import(pathToFileURL(resolve(root,'electric-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {contacts, taps, plans} = JSON.parse(readFileSync(0,'utf8'));

function trial({labels,links,faces,ages}, branches) {
  const stocks = new Map(Object.entries(labels).map(([k,v])=>[BigInt(k),v]));
  const field = new ElectricField(links,faces,links.map(([a,b,f])=>[a,b,R(...f.split('/'))]));
  const moves = [null,null], trace = [];
  function check() {
    for (const [x,s] of stocks)
      assert.deepEqual(field.enclosed([x]),R([0,1,1,1,0,-3,-3][s]));
    const active = links.filter(([x,y])=>
      materialTerms(kernel,'repair',stocks.get(BigInt(x)),stocks.get(BigInt(y))).length===4);
    assert.equal(active.length,moves.filter(x=>x===null).length);
  }
  check();
  for (let n=0;n<=5;n++) {
    contacts.forEach(([x,y],j)=>{
      if (ages[j]!==n) return;
      const {term,peer,outward} = field.compare(kernel,'repair',stocks,x,y,branches[j]);
      assert.equal(Math.abs(term.amplitudeHalves),1);
      assert.deepEqual(peer,R(-outward.n,outward.d));
      assert.deepEqual([term.left,term.right].sort(),[4,5]);
      moves[j]=term.changeThirds;
    });
    check();
    trace.push(taps.map(([x,y])=>{
      const v=field.read(x,y);
      assert.deepEqual(field.read(y,x),R(-v.n,v.d));
      return show(v);
    }));
    if (n<5) field.step();
  }
  return {moves,trace,lower:contacts.map(pair=>pair.find(x=>stocks.get(BigInt(x))===5))};
}

const results = plans.map(plan=>{
  const byBits = {};
  for (let a=0;a<4;a++) for (let b=0;b<4;b++) {
    const record=trial(plan,[a,b]);
    const bits=record.moves.map(x=>Math.abs(x)/3).join('');
    const row = byBits[bits] ??= {record,count:0};
    assert.deepEqual(row.record,record);
    row.count++;
  }
  assert.deepEqual(Object.keys(byBits).sort(),['00','01','10','11']);
  for (const row of Object.values(byBits)) assert.equal(row.count,4);
  return byBits;
});
console.log(JSON.stringify(results));
