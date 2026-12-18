// The gate is the Collider's. A phase control acts only on a crossing of
// the side link while the other negative occupies an intervening station.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {add, charges, free, input} from './collider.mjs';

const edges = [[2,3],[2,1],[2,5],[3,4],[0,1]];
const layers = [[0],[1,3],[2,4]];
const negative = (t,i) => charges[t.word[i]]<0;
const prob = v=>v.reduce((p,{z:[x,y]})=>p+x*x+y*y,0);
function phase(t,a,b) {
  const [x,y]=t.z;
  return {...t,z:[a*x-b*y,a*y+b*x]};
}
function electric(v, active, sign) {
  return v.map(t=>{
    const d=sign*t.fields.reduce((a,e,j)=>a+(active.includes(j)?0:e*e),0)/108;
    return phase(t,Math.cos(d),Math.sin(d));
  });
}
function step(v,j,[a,b]) {
  const active=layers[j%3];
  for (const k of active) {
    v=electric(v,[k],1);
    if (k!==2 || (a===1 && b===0)) {
      v=free(v,edges[k],k);
      continue;
    }
    const result=new Map();
    for (const t of v) {
      for (const u of free([t],edges[k],k)) {
        const cross = Number(negative(t,2))-Number(negative(u,2));
        const other = negative(t,3)||negative(t,4);
        add(result, cross && other ? phase(u,a,b*cross) : u);
      }
    }
    v=[...result.values()];
  }
  return electric(v,active,-1);
}
function probabilities(v) {
  assert.ok(Math.abs(prob(v)-1)<1e-10);
  return Array.from({length:6},(_,i)=>prob(v.filter(t=>negative(t,i))));
}

function interchange(v,angle) {
  let u=v.filter(t=>negative(t,5)).map(t=>({...t,tape:[negative(t,3),...t.tape]}));
  for (let j=6;j<11;j++) u=step(u,j,angle);
  const ends=u.filter(t=>negative(t,0)&&negative(t,4));
  const joined=new Map();
  for (const t of ends) add(joined,{...t,tape:t.tape.slice(1),z:[...t.z]});
  return [prob([...joined.values()]),prob(ends),prob(ends.filter(t=>t.tape[0]))];
}

function extra(v,angle) {
  for (let j=0;j<6;j++) {
    v=step(v,j,angle);
    if (j===2) v=v.map(t=>({...t,tape:[negative(t,0)]}));
  }
  return interchange(v,angle).slice(0,2);
}

function run({word,fields,angle,probe}) {
  assert.ok(Math.abs(angle[0]**2+angle[1]**2-1)<1e-13);
  if (probe) {
    const start=()=>probe.map(t=>input(t.word,t.fields,t.z));
    let v=start();
    for (let j=0;j<6;j++) v=step(v,j,angle);
    return [...interchange(v,angle).slice(0,2),...extra(start(),angle)];
  }
  let u=[input(word,fields)],crossing;
  const early=[],late=[];
  for (let j=0;j<14;j++) {
    u=step(u,j,angle);
    if (j<7) early.push(probabilities(u));
    if (j===5) crossing=interchange(u,angle);
    if (j===10||j===13)
      late.push([...probabilities(u),prob(u.filter(t=>negative(t,0)&&negative(t,4)))]);
  }
  // Split once on each possible question. Sum amplitudes over all unused
  // answers before taking the squared modulus for each of the eight designs.
  let split=[input(word,fields)];
  for (let j=0;j<8;j++) {
    split=step(split,j,angle);
    if (1<=j && j<=3)
      split=split.map(t=>({...t,tape:[...t.tape,negative(t,[4,0,2][j-1])]}));
  }
  const pairs=[];
  for (let mask=0;mask<8;mask++) {
    const merged=new Map();
    for (const t of split)
      add(merged,{...t,z:[...t.z],tape:t.tape.filter((_,k)=>mask&(1<<k))});
    const v=[...merged.values()];
    assert.ok(Math.abs(prob(v)-1)<1e-10);
    pairs.push(prob(v.filter(t=>negative(t,2)&&negative(t,5))));
  }
  crossing.push(...extra([input(word,fields)],angle));
  return {early,pairs,late,crossing};
}

console.log(JSON.stringify(JSON.parse(readFileSync(0,'utf8')).map(run)));
