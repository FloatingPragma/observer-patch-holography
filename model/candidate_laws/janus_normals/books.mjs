// Only decode the signed pages once each collector has received the whole book.
import assert from "node:assert/strict";
import { run, pageOf, wordsOf, journalVersions, digestOfRun } from "./janus.js";

const [level, first, count] = process.argv.slice(2).map(Number);
assert([0,1].includes(level));
const n = 20*4**level;
for (let seed=first; seed<first+count; seed++) {
  const {files, info} = run({mode:"sphere", level, seeds:[seed], named:"all",
    full:true, receipts:true});
  assert.equal(info.delivery, "full");
  assert(info.named.length === n && info.named.every(h => h.finished));
  const pages = files.get(`pages-${seed}.bin`);
  const words = wordsOf(files.get("journals-all.u32"));
  let at=0, book;
  for (let h=0; h<n; h++) {
    assert.equal(words[at], h);
    const stop = at + 2 + words[at+1];
    if (h === 0 || h === n-1) {
      const known = Array(n);
      for (const {runs} of journalVersions(words.subarray(at+2,stop))) {
        for (let i=0; i<runs.length; i+=2) {
          for (let j=runs[i]; j<runs[i+1]; j++) {
            assert.equal(known[j], undefined);
            known[j] = Array.from(pages.slice(3*j,3*j+3), b => {
              const [x,q,y,w] = pageOf(b);
              assert.equal(x*y,w);
              return [q,w,x,y];
            });
          }
        }
      }
      assert.equal(known.filter(Boolean).length, n);
      if (h === 0) book = known;
      else assert.deepEqual(book, known);
    }
    at = stop;
  }
  assert.equal(at, words.length);
  console.log(JSON.stringify([seed,digestOfRun(level,seed,files),book]));
}
