// Compare the six input directions with the exact area-weighted Collider step.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const root = resolve(process.argv[2], 'docs/LSS');
function checked(file, pin) {
  const data = readFileSync(resolve(root,file));
  assert.equal(createHash('sha256').update(data).digest('hex'), pin, file);
  return data;
}
const wasm = checked('engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked('electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
checked('sphere-field.js','f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e');
const {ElectricField,rational,showFraction} = await import(pathToFileURL(resolve(root,'electric-field.js')));
const {SphereField} = await import(pathToFileURL(resolve(root,'sphere-field.js')));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {geometry:{faces}, links, taps, labels, moves} = JSON.parse(readFileSync(0,'utf8'));

// A missing side of this finite dependency region contributes no first update.
const side = new Map();
faces.forEach((group,f)=>group.forEach(r=>r.forEach((x,j)=>{
  const key = [x,r[(j+1)%r.length]].join('/');
  assert.ok(!side.has(key));
  side.set(key,f);
})));
const chart = {
  left: links.map(([x,y])=>side.get(x+'/'+y) ?? -1),
  right: links.map(([x,y])=>side.get(y+'/'+x) ?? -1),
  faces: faces.length, corners: faces.map(group=>group.flat().length)
};
function follow(E,b) {
  const field = new SphereField(chart).load(E,b);
  const out = [];
  for (let n=0;n<2;n++) {
    field.step();
    for (const [x,y] of taps) {
      const i = links.findIndex(([a,z])=>a===Math.min(x,y)&&z===Math.max(x,y));
      const r = field.seam(i);
      out.push(showFraction(rational(x<y?r.n:-r.n,r.d)));
    }
  }
  return out;
}
const unit = k=>links.map((_,i)=>rational(Number(chart.left[i]===k)-Number(chart.right[i]===k)));
const tests = [0,1,2].map(i=>follow(unit(i),[]));
for (let k=0;k<3;k++) tests.push(follow([],faces.map((_,i)=>rational(Number(i===k)))));

// Circulating colour: restored stocks in either direction, all shifts retained.
const seed = new Map(Object.entries(labels).map(([v,s])=>[BigInt(v),s]));
for (const sign of [-1,1]) {
  const field = new ElectricField(links), stocks = new Map(seed);
  for (const [x,y] of sign===-1 ? moves : [...moves].reverse())
    field.compare(kernel,'exchange',stocks,x,y,0);
  assert.deepEqual(stocks,seed);
  const kick = links.map(([x,y])=>field.read(x,y));
  assert.deepEqual(kick,unit(0).map(t=>rational(BigInt(sign)*t.n,t.d)));
}
console.log(JSON.stringify(tests));
