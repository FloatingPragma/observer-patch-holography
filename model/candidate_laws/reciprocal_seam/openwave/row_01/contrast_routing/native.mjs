// Authenticate the Level 1 chart and replay each basis word with the Collider.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve,join} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values}=parseArgs({options:{archive:{type:'string'},ldc:{type:'string'},write:{type:'boolean'}}});
const local=path=>fileURLToPath(new URL(path,import.meta.url));
const engine=join(resolve(values.ldc??local('../../../../../../../large-defect-collider')),'docs/LSS');
const dir=join(values.archive,'level1');
const sha=b=>createHash('sha256').update(b).digest('hex');
const inputs={};
function checked(root,file,digest){
  const b=readFileSync(join(root,file));
  assert.equal(sha(b),digest,file);
  inputs[file]=digest;
  return b;
}
const m=JSON.parse(checked(dir,'manifest.json','af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3'));
assert.deepEqual([m.release,m.run,m.owners],['20261203-electric-seams-v1','level1',80]);
const file=name=>checked(dir,'material/'+name,m.files['level1/material/'+name].sha256);
const adj=file('neighbors.u32'), reverse=file('reverse.u8'), ports=file('ports.u8');
const rows=file('rows.u8'), electric=file('electric.i8');
const wasm=checked(engine,'engine/lss.wasm','2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
checked(engine,'electric-field.js','6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField,rational}=await import(pathToFileURL(join(engine,'electric-field.js')));
const edges=[], endpoints={};
for(let a=0;a<m.owners;a++) for(let s=0;s<3;s++){
  const i=3*a+s,b=adj.readUInt32LE(i*4),t=reverse[i];
  assert.deepEqual([adj.readUInt32LE((3*b+t)*4),reverse[3*b+t]],[a,s]);
  if(!(rows[48*a+7]&(1<<s))||!(rows[48*b+7]&(1<<t)))continue;
  if(a<b)edges.push([a,b]);
  endpoints[[a,b]]={owner:a,peer:b,slot:s,port:ports[i]};
}
assert.equal(edges.length,105);
const service=[[10,11],[11,10]].map(pair=>{
  const e=endpoints[pair], a=e.owner,s=e.slot;
  return {...e,rank:rows.readUInt16LE(48*a+8+2*s),receipt:rows[48*a+4+s],
    loads:[rows[48*a],rows[48*a+1]],primary:electric.readInt8(8*a+s)};
});
assert.deepEqual(service.map(e=>[e.rank,e.receipt,...e.loads,e.primary]),[[32,18,2,1,0],[32,24,0,1,0]]);
const gates=[[11,8],[9,6],[4,7]];
// Also move the original product across each target link on separate copies.
const deliveries=[[[11,9],[9,6]],[[11,8],[8,4],[4,7]]];
const words=Array.from({length:8},(_,mask)=>gates.filter((_,i)=>mask&(1<<i))).concat(deliveries);
const deliveryPorts=deliveries.map(route=>route.map(([a,b])=>[endpoints[[a,b]],endpoints[[b,a]]]));
const gatePorts=gates.map(([a,b])=>[endpoints[[a,b]],endpoints[[b,a]]]);
const sites=[0,4,6,7,8,9,10,11];
const regions=[[11,8,9,4],[6],[7],[10],[0]];
const opening=[[6,9,1],[9,11,1],[7,4,1],[0,4,1],[4,8,2],[8,11,2],[11,10,3]];
function raw(f){assert.equal(f.d,1n);return Number(f.n);}
const paths=[];
for(let b=1;b<=3;b++)for(let c=1;c<=3;c++){
  if(c===b)continue;
  for(let branch=0;branch<4;branch++)for(const [index,word] of words.entries()){
    const stock=new Map(Object.entries({0:6-b-c,4:4,6:b,7:c,8:4,9:4,10:6,11:0}).map(([a,x])=>[BigInt(a),x]));
    const field=new ElectricField(edges,[],opening.map(([a,b,j])=>[a,b,rational(j)]));
    function step(op,a,b,k=0){
      const r=field.compare(kernel,op,stock,a,b,k);
      assert.equal(raw(r.outward)+raw(r.peer),0);
      assert.equal(raw(r.outward)-raw(r.prior),r.term.changeThirds);
      if(op==='exchange')assert.equal(r.term.amplitudeHalves,2);
      return r.term;
    }
    const q=step('repair',10,11,branch);
    for(const [a,b] of word)step('exchange',a,b);
    const links=edges.map(([a,b])=>[a,b,raw(field.read(a,b))]).filter(w=>w[2]);
    paths.push([[b,c,6-b-c],[q.coin,q.collar,q.left,q.right,q.amplitudeHalves,q.changeThirds],
      index,sites.map(i=>stock.get(BigInt(i))),links,regions.map(region=>raw(field.enclosed(region)))]);
  }
}
assert.equal(paths.length,240);
const receipt={release:m.release,run:m.run,inputs,owners:m.owners,edges,service,gatePorts,deliveryPorts,
  basisPaths:paths.length,paths_sha256:sha(JSON.stringify(paths))};
if(values.write)writeFileSync(local('source.json'),JSON.stringify(receipt,null,2)+'\n');
else assert.deepEqual(receipt,JSON.parse(readFileSync(local('source.json'))));
console.log(JSON.stringify({source:service,paths:receipt.basisPaths,hash:receipt.paths_sha256}));
