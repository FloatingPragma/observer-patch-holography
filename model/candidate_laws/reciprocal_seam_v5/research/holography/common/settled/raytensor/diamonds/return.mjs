// The registered Collider gate, exposed in memory. Inputs are seat order
// DBACXZUT. All seven link readings remain coherent through the return.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';

function source(file,hash) {
  const x=readFileSync(join(process.argv[2],'docs/LSS',file),'utf8').replaceAll('\r\n','\n');
  assert.equal(createHash('sha256').update(x).digest('hex'),hash);
  return x;
}
const url=text=>'data:text/javascript;base64,'+Buffer.from(text).toString('base64');
const kernel=source('v5-kernel.js',
  '721d01a37db42cea1152741f27a328f88c7f370b8e8f1b8473de0b1f08045018');
const release=source('v5-release.js',
  'ea17eda7da716e9a383d2326124a7a6cedfd5a34d06b367a7205f5b6bd11bc68');
const {input,free}=await import(url(
  release.replace("'./v5-kernel.js'",JSON.stringify(url(kernel)))+'\nexport {input,free};\n'));
const {edges,words,middle}=JSON.parse(readFileSync(0,'utf8'));
const weight=({z:[x,y]})=>x*x+y*y;

function measure(label,background,initial,delta) {
  function odd(i) {
    const word=Array(8).fill(background),fields=[...initial];
    word[i]=label;
    if (i===1) fields[0]+=delta;
    return input(word,fields,[i===0?Math.SQRT1_2:-Math.SQRT1_2,0]);
  }
  function walk(v,visits) {
    for (const k of visits) v=free(v,edges[k],k);
    return v;
  }
  function atD(v) {
    assert.ok(Math.abs(v.map(weight).reduce((a,b)=>a+b,0)-1)<1e-10);
    return v.filter(t=>t.word[0]===label).map(weight).reduce((a,b)=>a+b,0);
  }
  const starts=words.map(seq=>walk([odd(0),odd(1)],seq));
  return starts.map(v=>words.map(seq=>middle.map(m=>atD(walk(v,[...m,...seq.toReversed()])))));
}
console.log(JSON.stringify([
  measure(4,0,[0,0,0,0,1,0,-1],0),
  measure(5,1,Array(7).fill(-2),4),
  measure(5,0,Array(7).fill(-2),3),
  measure(5,1,Array(7).fill(-1),4)
]));
