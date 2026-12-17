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
const {edges,words,middle,clock,period,population}=JSON.parse(readFileSync(0,'utf8'));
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
function durations({delivery,plans,fields}) {
  const tree=[...edges,[7,8],[8,9]];
  const visit=(v,k)=>free(v,tree[k],k);
  function layer(v,active) {
    // The seven neutral-tree fields and the link to H stay fixed.
    // Each call pays the full spectator price. Restore the excess
    // copies of that phase in a disjoint bank of simultaneous turns.
    assert.ok(active.every(k=>k<7));
    for (const k of active) v=visit(v,k);
    return v.map(t=>{
      const a=(active.length-1)*t.fields.reduce((s,e)=>s+e*e,0)/108;
      const [x,y]=t.z,c=Math.cos(a),s=Math.sin(a);
      return {...t,z:[x*c-y*s,x*s+y*c]};
    });
  }
  function launch(i,amplitude) {
    const word=[0,0,0,0,0,0,0,0,1,4];
    word[i]=4;
    return input(word,fields,[amplitude,0]);
  }
  function atY(v) {return v.filter(t=>t.word[9]===1).reduce((s,t)=>s+weight(t),0);}
  const first=visit([launch(0,1)],8);
  const service=visit(first,0);
  const response=visit(service,8);
  const results={pulse:atY(first),zero:atY(visit(first,8)),first:atY(response),
    yes:atY(response.filter(t=>t.word[0]===4)),
    hit:service.filter(t=>t.word[0]===4).reduce((s,t)=>s+weight(t),0),
    copied:atY(visit(service.map(t=>({...t,tape:[t.word[9]]})),8))};
  for (const [name,plan] of Object.entries(plans)) {
    results[name]=[];
    for (const i of [0,2,4]) {
      let v=[launch(i,Math.SQRT1_2),launch(i+1,i===4?Math.SQRT1_2:-Math.SQRT1_2)];
      for (const k of delivery) v=visit(v,k);
      v=visit(v,8);
      for (const active of plan) v=layer(v,active);
      v=visit(v,8);
      assert.ok(Math.abs(v.reduce((s,t)=>s+weight(t),0)-1)<1e-10);
      results[name].push(atY(v));
    }
  }
  return results;
}

function releaseTrain({label,background,fields,layers,weights,offset}) {
  const word=Array(8).fill(background);
  word[0]=label;
  const launches=[input(word,fields)];
  function layer(terms,keys) {
    // At most one exchange can move the sole tracer. Every term pays
    // all electric prices once, including a tracer outside the matching.
    const bank=new Map();
    for (const t of terms) {
      const position=t.word.indexOf(label);
      const k=keys.find(j=>edges[j].includes(position)) ?? keys[0];
      for (const out of free([t],edges[k],k)) {
        const seat=out.word.indexOf(label);
        const old=bank.get(seat);
        if (old===undefined) bank.set(seat,out);
        else {
          assert.deepEqual(old.fields,out.fields);
          assert.deepEqual(old.word,out.word);
          old.z=[old.z[0]+out.z[0],old.z[1]+out.z[1]];
        }
      }
    }
    return [...bank.values()];
  }
  const rows=Array.from({length:2},()=>Array.from({length:4},()=>Array(8).fill(0)));
  let v=launches;
  for (let n=0;n<offset+weights.length;n++) {
    if (n>=offset) {
      const after=layer(layer(v,[0,2]),[4,6]);
      for (const [j,terms] of [v,after].entries()) {
        assert.ok(Math.abs(terms.reduce((s,t)=>s+weight(t),0)-1)<1e-10);
        for (const t of terms)
          rows[j][n%4][t.word.indexOf(label)]+=weights[n-offset]*weight(t);
      }
    }
    for (const keys of layers) v=layer(v,keys);
  }
  return rows;
}

function populations({label,background,fields,delta,preparations,visits,repeat}) {
  function launch(i,sign) {
    const word=Array(8).fill(background),links=[...fields];
    word[i]=label;
    for (let j=0;j<i;j++) links[j]+=delta;
    return input(word,links,[sign*Math.SQRT1_2,0]);
  }
  function run(terms,seq) {
    // Both constant-price realizations. Serializing disjoint turns
    // changes only a phase common to the whole launch.
    for (const k of seq) terms=free(terms,edges[k],k);
    return terms;
  }
  const hit=(v,k)=>v.filter(t=>t.word[k]===label).reduce((s,t)=>s+weight(t),0);
  return preparations.map(seq=>[0,2,4].map(i=>{
    let v=run([launch(i,1),launch(i+1,i===4?1:-1)],seq);
    return [[],repeat].map(extra=>{
      v=run(v,extra);
      const sites=Array.from({length:8},(_,k)=>hit(v,k));
      assert.ok(Math.abs(sites.reduce((a,b)=>a+b)-1)<1e-10);
      const helpers=visits.map(([k,a,b])=>{
        const empty=v.filter(t=>t.word[k]!==label);
        return [hit(run(empty,[...a,...b]),k),hit(run(empty,[...b,...a]),k)];
      });
      return [...sites,...helpers.flat()];
    });
  }));
}

console.log(JSON.stringify(population?populations(population):period?releaseTrain(period):clock?durations(clock):[
  measure(4,0,[0,0,0,0,1,0,-1],0),
  measure(5,1,Array(7).fill(-2),4),
  measure(5,0,Array(7).fill(-2),3),
  measure(5,1,Array(7).fill(-1),4)
]));
