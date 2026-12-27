// Count at three disjoint panels. Only payment opcodes enter the measurements.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { loadReplay } from './replay.mjs';

const near = JSON.parse(readFileSync(new URL('./contacts.json', import.meta.url)));
const edges = near.flatMap((row,b) => row.includes(40)
  ? [[b,...row.filter(j => j !== 40).sort((a,b) => a-b)]] : []);

function observe({tape,start}, reversed) {
  const counts = [], words = [];
  for (let h=0; h<near.length; ++h) {
    const row = [0,0,0,0,0,0];
    const word = Buffer.from(tape.subarray(start[h],start[h+1]));
    for (let j=0; j<word.length; ++j) {
      word[j] &= 7;
      row[word[j]]++;
    }
    words.push(createHash('sha256').update(word).digest('hex'));
    counts.push(row);
  }
  function intake(h, b) {
    const payers = near[h].filter(i => i !== 40).sort((a,b) => a-b);
    if (reversed) payers.reverse();
    const slot = payers.indexOf(b);
    assert.ok(slot >= 0);
    return counts[h][3+slot];
  }
  const totals = [0,0,0];
  for (const [b,l,r] of edges) {
    const three = [counts[b][near[b].indexOf(40)], intake(l,b), intake(r,b)];
    assert.ok(Math.max(...three)-Math.min(...three) <= 1);
    three.forEach((v,j) => totals[j] += v);
  }
  const digest = createHash('sha256').update(JSON.stringify([counts,words])).digest('hex');
  return {counts,words,summary:{totals,digest}};
}

const {run} = await loadReplay(process.argv[2]);
for (const seed of [1541,1542]) {
  const release = extra => observe(run(seed,0,0,extra),seed === 1542);
  const grant = (h,n) => Array(n).fill(h);
  for (const [b,l,r] of edges) {
    const one = release(grant(b,19440));
    const two = release([...grant(l,6480),...grant(r,6480)]);
    let different = 0;
    for (let h=0; h<near.length; ++h) {
      if ([b,l,r].includes(h)) continue;
      assert.deepEqual(one.counts[h],two.counts[h]);
      if (one.words[h] !== two.words[h]) different++;
    }
    console.log(JSON.stringify({seed,b,one:one.summary,two:two.summary,different}));
  }
  const all = release(near.flatMap((_,i) => grant(i,(i+1)**2+7)));
  console.log(JSON.stringify({seed,all:all.summary}));
  for (const [b,l,r] of edges) {
    const base = [...grant(b,120),...grant(l,2700),...grant(r,2700)];
    const one = run(seed,0,0,[...base,...grant(b,771)]);
    const two = run(seed,0,0,[...base,...grant(l,257),...grant(r,257)]);
    const hashes = [createHash('sha256'),createHash('sha256')];
    const labels = [];
    for (let h=0; h<near.length; ++h) {
      if ([b,l,r].includes(h)) continue;
      const [x,y] = [one,two].map(({tape,start},i) => {
        const word = tape.subarray(start[h],start[h+1]);
        hashes[i].update(h+':'+word.length+':').update(word);
        return word;
      });
      assert.deepEqual(x.map(v => v & 7),y.map(v => v & 7));
      if (x.some((v,i) => v !== y[i])) labels.push(h);
    }
    console.log(JSON.stringify({seed,buffered:b,labels,books:hashes.map(hash => hash.digest('hex'))}));
  }
}
