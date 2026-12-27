// The surveyor supplies anonymous grants. Only the scorer sees the chart and digests.
import { createInterface } from 'node:readline';
import { createHash } from 'node:crypto';
import assert from 'node:assert/strict';
import { loadReplay } from './replay.mjs';

const hash = data => createHash('sha256').update(data).digest('hex');
const {ordinary} = await loadReplay(process.argv[2]);
const {opening,release} = ordinary(process.argv[3]);
const {near,hand,inactive} = opening;
const sink = hand.length-1;
const names = Array.from({length:sink},(_,i) => i).filter(i => !inactive.includes(i));

// Hide compact positions and the parity of the lane behind stable local names.
let state = 14370129;
for (let k=names.length-1; k>0; k--) {
  state = (Math.imul(state,1664525)+1013904223) >>> 0;
  const j = Math.floor((k+1)*state/4294967296);
  [names[k],names[j]] = [names[j],names[k]];
}

function chart() {
  const anonymous = new Map(names.map((h,i) => [h,i]));
  const peers = i => near.slice(3*i,3*i+3);
  return names.map(i => peers(i).map(j => j === sink ? null :
    [anonymous.get(j),peers(j).filter(k => k !== sink).sort((a,b) => a-b).indexOf(i)]));
}

function firstBlock(word, original) {
  let mask = 0;
  for (const byte of word) {
    const op = byte & 7;
    if (op < 3) return original ? [op,mask !== 0] : mask;
    mask |= 1 << (op-3);
  }
  return null;
}

console.log(names.length);
for await (const line of createInterface({input:process.stdin,crlfDelay:Infinity})) {
  const [kind,pay] = JSON.parse(line);
  if (kind === 'audit') {
    assert.deepEqual(pay,chart());
    console.log('true');
    continue;
  }
  assert.equal(pay.length,names.length);
  const grants = names.flatMap((i,j) => Array(pay[j]).fill(i));
  const {tape,start,payments} = release({stock:1,grants,reverse:kind === 'control'});
  const data = names.map(i => {
    const word = tape.subarray(start[i],start[i+1]);
    if (kind === 'held' || kind === 'control') return hash(word.map(t => t & 7));
    return firstBlock(word,kind === 'original');
  });
  const seal = hash(tape);
  if (kind === 'original') assert.equal(seal,opening.reference.ordinary.hashes.tape);
  console.log(JSON.stringify({data,seal,payments}));
}
