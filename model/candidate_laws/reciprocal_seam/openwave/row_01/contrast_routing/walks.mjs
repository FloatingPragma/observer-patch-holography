// Replay the within-history gates independently using the pinned Collider and chart.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {resolve,join} from 'node:path';
import {parseArgs} from 'node:util';
import assert from 'node:assert/strict';

const {values}=parseArgs({options:{ldc:{type:'string'}}});
const local=path=>fileURLToPath(new URL(path,import.meta.url));
const engine=join(resolve(values.ldc??local('../../../../../../../large-defect-collider')),'docs/LSS');
const sha=bytes=>createHash('sha256').update(bytes).digest('hex');
const source=JSON.parse(readFileSync(local('source.json')));
const receipt=JSON.parse(readFileSync(local('walks.json')));
assert.equal(receipt.manifest_sha256,source.inputs['manifest.json']);
function pinned(name) {
  const bytes=readFileSync(join(engine,name));
  assert.equal(sha(bytes),source.inputs[name]);
  return bytes;
}
const kernel=(await WebAssembly.instantiate(pinned('engine/lss.wasm'))).instance.exports;
pinned('electric-field.js');
const {ElectricField,rational}=await import(pathToFileURL(join(engine,'electric-field.js')));
const initial=[[6,9,1],[9,11,1],[7,4,1],[0,4,1],[4,8,2],[8,11,2],[11,10,3]];
const histories=[];
function palindrome(walk) {
  const steps=walk.slice(1).map((b,i)=>[walk[i],b]);
  return steps.concat(steps.slice(0,-1).reverse());
}
const words={direct:palindrome([10,11]),around:palindrome([10,36,39,37,9,6,7,4,8,11]),
  singles:palindrome([11,9,6,7,4]),crossing:[[10,11],[9,6]],probe:[[11,8]]};
for(let b=1;b<=3;b++)for(let c=1;c<=3;c++){
  if(b===c) continue;
  for(let j=0;j<4;j++)for(const [name,word] of Object.entries(words)){
    const stocks=new Map(Array.from({length:source.owners},(_,i)=>[BigInt(i),0]));
    for(const [i,x] of [[6,b],[7,c],[0,6-b-c],[4,4],[8,4],[9,4],[10,6]])stocks.set(BigInt(i),x);
    const f=new ElectricField(source.edges,[],initial.map(([a,b,q])=>[a,b,rational(q)]));
    const q=f.compare(kernel,'repair',stocks,10,11,j).term;
    const start=[[...stocks],[...f.seams]];
    const one=([a,d])=>{
      const r=f.compare(kernel,'exchange',stocks,a,d,0);
      assert.equal(r.outward.n,-r.peer.n);
      assert.equal(r.term.amplitudeHalves,2);
      return [a,d,r.term.left,r.term.right,r.term.changeThirds];
    };
    histories.push([[b,c,6-b-c],[q.coin,q.collar,q.left,q.right,q.amplitudeHalves,q.changeThirds],
      name,word.map(one),[...word].reverse().map(one)]);
    assert.deepEqual([[...stocks],[...f.seams]],start);
  }
}
assert.equal(histories.length,receipt.registered.trials);
assert.equal(sha(JSON.stringify(histories)),receipt.registered.paths_sha256);
console.log(histories.length,'Collider histories including every forward and reverse pulse verified.');
