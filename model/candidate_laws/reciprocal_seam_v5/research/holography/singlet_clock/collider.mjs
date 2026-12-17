// Ask the Collider for every adjacent two-name release and every spectator.
// On a path, swapping across one cut changes only that cut's electric link.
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
const {repair,charges}=await import(url(kernel));
const clock=process.argv[3]==='clock';
const names=clock?[1,4]:process.argv[3]==='vacancy'?[0,1,4,5]:
  process.argv[3]==='neutral'?[1,2,3,4,5]:[1,2,3,5], table=[];
for(let f=clock?-85:-9; f<=(clock?0:9); f++) {
  for(const a of names) for(const b of names) {
    // Equal single loads pass primary unchanged. A vacancy in the dimer
    // test is explicitly supplied after primary, with no claimed history.
    if (a && b) assert.deepEqual(repair(a,b,f),[{left:a,right:b,flux:f,collar:null,amplitude:1}]);
    const terms=free([input([a,b],[f])],[0,1],0);
    assert.equal(terms.length,a===b?1:2);
    const out=[[0,0],[0,0]];
    for (const t of terms) {
      const moved=t.word[0]!==a;
      assert.deepEqual(t.word,moved?[b,a]:[a,b]);
      assert.deepEqual(t.fields,[f+charges[t.word[0]]-charges[a]]);
      assert.deepEqual(t.tape,[]);
      out[Number(moved)]=t.z;
    }
    table.push([f,a,b,...out.flat()]);
  }
}
console.log(JSON.stringify({charges,table}));
