// Native one- and two-signal controls and three-signal release on the step guide.
// Read the Collider's signed exchange columns when an LDC checkout is supplied.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [rankText, stepsText, root] = process.argv.slice(2);
const rank = Number(rankText), steps = Number(stepsText);
assert.ok([1,2,3].includes(rank) && Number.isSafeInteger(steps) && steps>0);
const chart = JSON.parse(readFileSync(new URL('step.json',import.meta.url)));
const sites = chart.holders, n = sites.length, prio = chart.priorities;
let coefficient = .5;
if(root) {
  const local = name => resolve(root, 'docs/LSS',name);
  const bytes = readFileSync(local('engine/lss.wasm'));
  assert.equal(createHash('sha256').update(bytes).digest('hex'),
    '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
  const {instance:{exports:k}}=await WebAssembly.instantiate(bytes);
  assert.equal(k.electric_abi_version(),1);
  const {enrolledSphere}=await import(pathToFileURL(local('native-preparation.js')));
  const {wiring,seed} = enrolledSphere({level:4,seed:chart.seed});
  assert.equal(seed,String(chart.seed));
  for(let j=1;j<n;j++)for(const [a,b] of [[sites[j-1],sites[j]],[sites[j],sites[j-1]]])
    assert.ok(wiring.peers.slice(3*a,3*a+3).includes(b));
  for(const a of [0,4])for(const b of [0,4]){
    assert.equal(k.electric_charge_thirds(a),0);
    assert.equal(k.electric_term_count(1,a,b),1);
    const col=Array.from({length:6},(_,i)=>k.electric_term_value(1,a,b,0,i));
    assert.deepEqual(col,[b,a,2,-1,0,0]);
    coefficient=col[2]/4;
  }
}
const sequence=prio.map((_,i)=>i).sort((a,b)=>prio[a]-prio[b]);
const height=[0];
for(let j=1;j<n-1;j++)height.push(height[j-1]+Math.sign(prio[j]-prio[j-1]));
const prefix=[];
for(let h=Math.min(...height);h<2*Math.ceil(Math.max(...height)/2);h++)
  for(let j=0;j<n-1;j++)if(height[j]<=h && (h-height[j])%2===0)prefix.push(j);
const pairs = j=>j*(j-1)/2, triples=j=>j*(j-1)*(j-2)/6;
const size = [1,n,pairs(n),triples(n)][rank];
const buf=readFileSync(0);
assert.equal(buf.length,16*size);
const v=new Float64Array(buf.buffer,buf.byteOffset,2*size);
function turn(x,y,g) {
  const a=2*x,b=2*y, r=v[a]-v[b],i=v[a+1]-v[b+1];
  const re=(r-g*i)*coefficient, im=(i+g*r)*coefficient;
  v[a]-=re; v[a+1]-=im; v[b]+=re; v[b+1]+=im;
}
function gate(j,g){
  // Rank-ordered addresses. Equal neighbouring readings are fixed.
  if(rank===1){turn(j,j+1,g);return;}
  if(rank===2){
    for(let y=j+2;y<n;y++){const k=pairs(y)+j;turn(k,k+1,g);}
    for(let x=0;x<j;x++)turn(pairs(j)+x,pairs(j+1)+x,g);
    return;
  }
  for(let z=j+2;z<n;z++){
    const base=triples(z);
    for(let y=j+2;y<z;y++){const k=base+pairs(y)+j;turn(k,k+1,g);}
    for(let x=0;x<j;x++)turn(base+pairs(j)+x,base+pairs(j+1)+x,g);
  }
  for(let i=0;i<pairs(j);i++)turn(triples(j)+i,triples(j+1)+i,g);
}
for(let k=prefix.length-1;k>=0;k--)gate(prefix[k],-1);
for(let t=0;t<steps;t++)for(const j of sequence)gate(j,1);
for(const j of prefix)gate(j,1);
process.stdout.write(buf);
