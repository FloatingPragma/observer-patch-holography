// The instrument sees the four local opcodes outside the shared contact.
// Keep the two shared opcodes only for indexing a comparison after the run.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { loadReplay } from './replay.mjs';

function read(book, h) {
  // 28 sends on (15,35,31) and hears (15,31,35) in ascending priority.
  // 31 sends on (28,36,18) and hears (18,28,36). Middle stays middle.
  const [send, debit, credit] = h === 28 ? [2,75,138] : [0,777,-564];
  let d = 0, c = 0, raw = 0, high = 0;
  const matches = [];
  for (const byte of book) {
    const k = byte & 7;
    assert.ok(k < 6);
    if (k === send || k === 4) {
      matches.push([(k === send) === (h === 28), high, c]);
      continue;
    }
    if (k < 3) d++;
    else c++;
    raw = debit*d + credit*c;
    high = Math.max(high, raw);
  }
  return { matches, end: [d,c,raw,high] };
}

function compare(seed, grants, first, second) {
  const a = read(first, 28), b = read(second, 31);
  assert.equal(a.matches.length, b.matches.length);
  const digest = createHash('sha256');
  let low = 0, high = 0, forwards = 0, error = 0;
  for (let j = 0; j < a.matches.length; ++j) {
    const [forward, u, c] = a.matches[j], [same, v, k] = b.matches[j];
    assert.equal(forward, same);
    forwards += Number(forward);
    low = Math.min(low, u-v);
    high = Math.max(high, u-v);
    // Compare external credits alone. Pure source 0 gives 30,000 and 34,800.
    error = Math.max(error, Math.abs(29*c-25*k));
    digest.update(JSON.stringify([+forward,u,v,c,k])+'\n');
  }
  const ends = [a.end,b.end];
  return {seed, grants, ends, forward: forwards, back: a.matches.length-forwards,
          gap: [low,high], error, digest: digest.digest('hex')};
}

const {run,cases} = await loadReplay(process.argv[2]);
for (const {seed,source,dose,readers} of cases) {
  const books = [28,31].map(h => Buffer.from(readers[h].words,'base64'));
  console.log(JSON.stringify(compare(seed,source ? [0,dose,0] : [dose,0,0],...books)));
}
for (const seed of [1541,1542]) {
  for (const grants of [[32400,32400,0],[12347,54321,0],[557,19003,0],[0,0,20000]]) {
    const [a,b,c] = grants;
    const {tape,start} = run(seed,a,b,Array(c).fill(36));
    const books = [28,31].map(h => tape.subarray(start[h],start[h+1]));
    console.log(JSON.stringify(compare(seed,grants,...books)));
  }
}
