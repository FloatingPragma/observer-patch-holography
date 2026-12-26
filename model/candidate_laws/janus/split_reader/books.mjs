// Ordinary Janus v1 settlements. Emit only the delivered questions and verdicts.
import assert from "node:assert/strict";
import { pinned } from "../pinned.mjs";

const [root, firstSeed, count] = process.argv.slice(2);
assert(process.argv.length === 5 && /^\d+$/.test(firstSeed) && /^\d+$/.test(count),
       "Usage: node books.mjs kernelPath firstSeed count");
const first = Number(firstSeed), size = Number(count);
assert(size > 0 && Number.isSafeInteger(first + size), "Invalid seed range");
const { run, screen, pageOf, wordsOf, journalVersions, digestOfRun } = await pinned(root);
const level = 1;
const { n, across, back } = screen(false, level);
assert.equal(n, 80);

// Each journal lists newly received seals as ranges of author addresses.
// Resolve a seal only when it appears. Check every incoming signed prefix
// against the copy in the corresponding author's seal in this same book.
function finalBook(home, words, pages, receipts) {
  const book = new Array(n);
  const versions = journalVersions(words);
  for (const [i, { version, runs }] of versions.entries()) {
    assert.equal(version, 4 + i);
    assert(runs.length > 0);
    for (let j = 0; j < runs.length; j += 2) {
      const start = runs[j], end = runs[j+1];
      assert(start < end && end <= n);
      for (let h = start; h < end; h++) {
        assert.equal(book[h], undefined);
        if (!i) assert.equal(h, home);
        book[h] = pages.slice(3*h, 3*h + 3);
      }
    }
    if (!i) assert(book[home]);
  }
  for (let k = 0; k < 3*n; k++) {
    const own = book[across[k]];
    assert(own && own.length === 3);
    for (let slot = 0; slot <= back[k]; slot++) {
      assert.equal(receipts[3*k + slot], own[slot]);
    }
  }
  return book;
}

function read(files, seed) {
  const words = wordsOf(files.get("journals-all.u32"));
  const pages = files.get(`pages-${seed}.bin`);
  const receipts = files.get(`receipts-${seed}.bin`);
  assert.equal(pages.length, 3*n);
  assert.equal(receipts.length, 9*n);
  let at = 0, book;
  for (let h = 0; h < n; h++) {
    assert.equal(words[at], h);
    const stop = at + 2 + words[at+1];
    if (h === 0 || h === 79) {
      const final = finalBook(h, words.subarray(at + 2, stop), pages, receipts);
      if (h === 0) book = final;
      else assert.deepEqual(final, book);
    }
    at = stop;
  }
  assert.equal(at, words.length);
  return book.map(triple => Array.from(triple, byte => {
    const [x, q, y, w] = pageOf(byte);
    assert(q < 12 && x*y === w);
    return [q, w];
  }));
}

for (let seed = first; seed < first + size; seed++) {
  const { files } = run({ mode: "sphere", level, seeds: [seed], named: "all",
                          full: true, receipts: true });
  const obs = read(files, seed);
  console.log(JSON.stringify([seed, digestOfRun(level, seed, files), obs]));
}
