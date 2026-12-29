// Deliver sealed signs and receipt prefixes, without the contact table or tape.
import assert from "node:assert/strict";
import { pinned } from "../../pinned.mjs";

const [root, ...args] = process.argv.slice(2);
const [level, first, count] = args.map(Number);
const {run, pageOf, wordsOf, journalVersions, digestOfRun} = await pinned(root);
const n = 20*4**level;
function reports(value) {
  assert.notEqual(value, 255);
  const [x,,y,w] = pageOf(value);
  assert.equal(x*y, w);
  return [x,y,w];
}

for (let seed=first; seed<first+count; seed++) {
  const {files, info} = run({mode:"sphere", level, seeds:[seed],
    named:"all", full:true, receipts:true});
  assert.equal(info.delivery, "full");
  assert(info.named.length===n && info.named.every(h=>h.finished));
  const pages = files.get(`pages-${seed}.bin`);
  const inbox = files.get(`receipts-${seed}.bin`);
  const words = wordsOf(files.get("journals-all.u32"));
  let at=0;
  const logs=[];
  for (let h=0; h<n; h++) {
    assert.equal(words[at],h);
    const stop = at+2+words[at+1];
    const seen = new Set();
    const log = [];
    for (const {runs} of journalVersions(words.subarray(at+2,stop))) {
      const row=[];
      for (let k=0; k<runs.length; k+=2) {
        for (let i=runs[k]; i<runs[k+1]; i++) {
          assert(i<n && !seen.has(i));
          seen.add(i);
          row.push(i);
        }
      }
      assert(row.length);
      log.push(row);
    }
    assert.equal(seen.size,n);
    logs.push(log);
    at=stop;
  }
  assert.equal(at,words.length);
  const own=Array.from(pages,reports);
  const receipts=[];
  for (let j=0; j<inbox.length; j+=3) {
    const prefix=Array.from(inbox.slice(j,j+3)).filter(b=>b!==255);
    assert(prefix.length>0);
    receipts.push(prefix.map(reports));
  }
  console.log(JSON.stringify([seed,digestOfRun(level,seed,files),own,receipts,logs]));
}
