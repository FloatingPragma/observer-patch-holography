// Ordinary Level-indexed repair v0.1. Use the same three pinned files as read.mjs.
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
import { loadReplay } from '../replay.mjs';

const { ordinary, settle } = await loadReplay(process.argv[2]);
const emit = row => process.stdout.write(JSON.stringify(row) + '\n');

if (process.argv[3] === 'archives') {
  // The reader passes only the public opening of each authenticated R1 history.
  for (const opening of JSON.parse(readFileSync(0, 'utf8'))) {
    const z = settle(opening, {stock: 4});
    const rows = {};
    for (const [k,v] of Object.entries(z)) {
      if (ArrayBuffer.isView(v)) {
        rows[k] = Array.from(v, Number);
        assert.ok(rows[k].every(Number.isSafeInteger));
      }
    }
    emit(rows);
  }
} else {
  const { opening, release } = ordinary('neighbours');
  const bank = release({stock: 4});
  const follow = (hand, grants, reverse = false) =>
    settle({...opening, hand}, {stock: 1, grants, reverse});

  function record(z, setting) {
    const books = Array.from({length: 38}, (_, i) =>
      Buffer.from(z.tape.slice(z.start[i], z.start[i+1])).toString('hex'));
    emit({setting, books});
  }

  record(bank, {stock: 4});
  const base = [5,34,36,35,15,37,31,7,31];
  for (const extra of [9,24]) {
    const grants = base.concat(extra);
    record(follow(bank.hand, grants), {grants});
  }

  // Matched releases with a hidden amount at 0. Only terminal hands
  // survive a release. The other grants lie outside both frontiers.
  if (process.argv[3] === 'controls') {
    let seed = 17835391;
    const draw = n => Math.floor(n*((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296));
    const vector = n => Array.from({length:n}, () => draw(38));
    const ring = [6,8,12,14,16,18];
    for (let k=0; k<40; k++) {
      const prior = vector(draw(33)), amount = 1+draw(24);
      const outside = vector(draw(24)).filter(i => ![0,3,5,11,...ring].includes(i));
      for (const reverse of [false,true]) {
        const {hand} = follow(bank.hand, prior, !reverse);
        for (const moved of [false,true]) {
          const grants = outside.concat(Array(amount-Number(moved)).fill(0));
          if (moved) grants.push(ring[k%6]);
          record(follow(hand, grants, reverse), {k, reverse, moved, amount});
        }
      }
    }
  }

  // Test the same third payments after changing the earlier history.
  if (process.argv[3] === 'phase') {
    let seed = 1736137;
    const draw = n => Math.floor(n*((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/4294967296));
    const extras = n => Array.from({length: 1+draw(n)}, () => draw(38));
    for (let k=0; k<384; k++) {
      const prior = extras(48), grants = base.concat(extras(11));
      for (const reverse of [false,true]) {
        const {hand} = follow(bank.hand, prior, !reverse);
        record(follow(hand, grants, reverse), {k, reverse});
      }
    }
    record(follow(bank.hand, base.concat([31,31,31])), {skew: 31});
  }
  if (process.argv[3] === 'wrap') {
    for (const reverse of [false,true]) {
      record(follow(bank.hand, Array(8192).fill(0), reverse), {reverse});
    }
  }
}
