// A separate follow-up. Count the two outside payers individually.
// Keep the ordered outside payment word only for an information-loss check.
import { createHash } from 'node:crypto';
import { loadReplay } from './replay.mjs';

function outside(book, h, reversed) {
  const values = [0,0,0,0], word = [];
  for (const byte of book) {
    const k = byte & 7;
    if (k === 4 || k === (h === 28 ? 2 : 0)) continue;
    const slot = k < 3 ? k - Number(h === 31) : (k === 3) !== reversed ? 2 : 3;
    values[slot]++;
    word.push(slot);
  }
  return {values, digest: createHash('sha256').update(Buffer.from(word)).digest('hex')};
}

const {run} = await loadReplay(process.argv[2]);
for (const seed of [1541,1542]) {
  for (const [a,b,site,count] of [[431,1973,36,3449],[23117,283,36,6301],
                                [0,0,15,20000],[30780,0,37,0],[0,0,37,64800]]) {
    const {tape,start} = run(seed,a,b,Array(count).fill(site));
    const book = h => tape.subarray(start[h],start[h+1]);
    const pair = [28,31].map(h => outside(book(h),h,seed === 1542));
    const witness = book(30).reduce((n,byte) => n + Number((byte & 7) >= 3),0);
    console.log(JSON.stringify({seed,a,b,site,count,pair,witness}));
  }
}
