// The only release gate used here is the Collider gate. The sign controls
// change either its transmitted part or the phase of a double occupation.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {input, free, add, charges} from './collider.mjs';

const cases = JSON.parse(readFileSync(0,'utf8'));
const weight = ({z:[a,b]}) => a*a+b*b;
const rate = terms => terms.reduce((s,t)=>s+weight(t),0);
const minus = x => charges[x]<0;
const same = (a,b,f) => a.every((x,j)=>f(x)===f(b[j]));

function visit(v,k,model) {
  const edge = [0,k+1];
  if (model==='ordinary') return free(v,edge,k);
  const out = new Map();
  for (const t of v) {
    const crossing = t.word.slice(1,k+1).filter(minus).length;
    const both = minus(t.word[0]) && minus(t.word[k+1]);
    for (const a of free([t],edge,k)) {
      if (minus(a.word[0])!==minus(t.word[0]) && crossing%2)
        a.z = a.z.map(x=>-x);
      if (model==='graded' && both) a.z = [a.z[1],-a.z[0]];
      add(out,a);
    }
  }
  return [...out.values()];
}

function run({word,fields,odd},model) {
  const initial = word.map(minus);
  assert.equal(initial.filter(Boolean).length,2);
  const prefix = [0,1,2].find(k=>initial[0]===initial[1+(k+1)%3]);
  let start = [input(word,fields)];
  if (odd) {
    const c = word.map(x => x===1 ? 2 : x===2 ? 1 : x);
    assert.ok(word.includes(1) && word.includes(2));
    start = [input(word,fields,[Math.SQRT1_2,0]),input(c,fields,[-Math.SQRT1_2,0])];
  }
  for (let j=0; j<prefix; j++) start=visit(start,j,model);
  assert.ok(Math.abs(rate(start)-1)<1e-12);
  start = start.filter(t => same(t.word,word,k=>charges[k]));
  for (const t of start) assert.deepEqual(t.fields,fields);
  const pass = rate(start);
  const leaf = j=>1+(prefix+j)%3;
  const step = (u,j)=>visit(u,leaf(j)-1,model);
  const retain = v=>rate(v.filter(t=>same(t.word,word,minus)));
  function mark(v,who) {
    return v.map(t=>({...t,tape:[...t.tape,minus(t.word[who])]}));
  }

  const returns = [];
  for (let mask=0; mask<8; mask++) {
    let v = start;
    for (let j=0; j<3; j++) v=step(v,j);
    for (let j=0; j<3; j++) if (mask & 1<<j) v=mark(v,leaf(j));
    for (let j=3; j<6; j++) v=step(v,j);
    assert.ok(Math.abs(rate(v)-pass)<1e-12);
    returns.push(retain(v));
  }
  let monitored=start;
  for (let j=0; j<6; j++) monitored=mark(step(monitored,j),leaf(j));
  const later=[];
  let u=start;
  for (let j=0; j<31; j++) {
    u=step(u,j);
    if ([7,11,17,31].includes(j+1)) {
      assert.ok(Math.abs(rate(u)-pass)<1e-12);
      later.push(word.map((_,i)=>rate(u.filter(t=>minus(t.word[i])))));
    }
  }
  return {prefix,pass,returns,monitored:retain(monitored),later};
}

console.log(JSON.stringify(cases.map(item=>Object.fromEntries(
  ['ordinary','twisted','graded'].map(m=>[m,run(item,m)])))));
