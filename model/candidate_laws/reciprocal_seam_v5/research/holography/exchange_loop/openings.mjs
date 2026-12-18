// Feed source.py on stdin. The reported opening list determines all the misses too.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {initialLabel, simulate, loads} from './collider.mjs';

const data = JSON.parse(readFileSync(0,'utf8'));
const {keys,initial,pairs,seed,homes,walls,inside,pilot,start,attempts,manifest} = data;
const ready = labels => homes.every(i => loads[labels[i]]===1) && walls.every(i => loads[labels[i]]===2);
function sharp(shot,stockShot=shot) {
  const stocks = keys.map((k,i) => initialLabel(initial[i],k,seed,stockShot));
  return simulate(stocks,pairs,{seed,shot,keys});
}
function capture(shot,stockShot=shot) {
  const {labels,electric} = sharp(shot,stockShot);
  assert.ok(ready(labels));
  return {shot:stockShot,word:homes.map(i=>labels[i]),fields:inside.map(i=>electric[i])};
}
const original = sharp(0);
assert.ok(!ready(original.labels));
// The load recursion is independent of every single's internal letter.
// On success repeat with the addressed stock at every home, including spectators.
const dummy = initial.map(x=>[0,4,6][x]);
const opened = [];
for (let shot=start; shot<start+attempts; shot++) {
  if (ready(simulate(dummy,pairs,{seed,shot,keys}).labels)) opened.push(capture(shot));
}
const out = {manifest,seed,start,attempts,original:original.electric,
             pilot:pilot.map(s=>capture(s)),opened};
if (data.matched) {
  out.fixed = opened[0].shot;
  out.repeats = data.matched;
  out.paired = [];
  for (let stock=start+attempts; stock<start+attempts+data.matched; stock++) {
    const r = capture(out.fixed,stock);
    if (r.word.every((x,j)=>(x===5)===(j===0||j===4))) out.paired.push(r);
  }
}
console.log(JSON.stringify(out));
