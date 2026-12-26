// Intervene at one opening. Access the private tape only to set and audit
// the preparation. Compare both sets of delivered seals and signed receipts.
import assert from "node:assert/strict";
import { pinned } from "../pinned.mjs";

const [root, seedArg = "2012", homeArg = "0"] = process.argv.slice(2);
assert(root && process.argv.length <= 5 && /^\d+$/.test(seedArg) && /^\d+$/.test(homeArg),
       "Usage: node pulse.mjs kernelPath [seed [home]]");
const seed = Number(seedArg), home = Number(homeArg), level = 1;
const { run, screen, pageOf, OPP, wordsOf, journalVersions, digestOfRun } = await pinned(root);
const { n, across, back } = screen(false, level);
assert(n === 80 && home < n && Number.isSafeInteger(seed));

function settle(prepare) {
  const { files, info } = run({ level, seeds: [seed], named: "all", full: true, receipts: true,
                               prepare });
  assert.equal(info.delivery, "full");
  assert.equal(info.named.length, n);
  assert(info.named.every(({ finished }) => finished));
  const digest = digestOfRun(level, seed, files);
  const input = files.get(`opening-${seed}.bin`);
  assert.equal(input.length, 4*n);
  return { files, digest, input, prepared: info.prepared };
}

// Entry zero is the observer's own seal at version four. Read the actual
// journal ranges, including every later batch. No hop lengths enter here.
function read(files) {
  const words = wordsOf(files.get("journals-all.u32"));
  const pages = files.get(`pages-${seed}.bin`), copies = files.get(`receipts-${seed}.bin`);
  assert.equal(pages.length, 3*n);
  assert.equal(copies.length, 9*n);
  const entries = [];
  let at = 0;
  for (let h=0; h<n; h++) {
    assert.equal(words[at], h);
    const stop = at + 2 + words[at+1];
    const arrivals = Array(n).fill(null);
    const log = journalVersions(words.subarray(at+2, stop));
    for (const [r, { version, runs }] of log.entries()) {
      assert.equal(version, 4+r);
      assert(runs.length > 0);
      for (let j=0; j<runs.length; j+=2) {
        assert(runs[j] < runs[j+1] && runs[j+1] <= n);
        for (let i=runs[j]; i<runs[j+1]; i++) {
          assert.equal(arrivals[i], null);
          if (!r) assert.equal(i, h);
          arrivals[i] = r;
        }
      }
    }
    assert.equal(arrivals[h], 0);
    assert(!arrivals.includes(null));
    entries.push(arrivals);
    at = stop;
  }
  assert.equal(at, words.length);

  // The final book includes all seals. Also record every matching copy
  // in an incoming prefix, including the earlier pages of that author.
  const holders = Array.from(pages, (_, k) => [Math.floor(k/3)]);
  for (let k=0; k<3*n; k++) {
    for (let j=0; j<=back[k]; j++) {
      const index = 3*across[k]+j;
      assert.equal(copies[3*k+j], pages[index]);
      holders[index].push(Math.floor(k/3));
    }
  }
  for (const group of holders) group.sort((a, b) => a - b);
  return { pages, holders, entries };
}

function compare(left, right) {
  assert.deepEqual(left.entries, right.entries, "The collection schedule changed");
  assert.deepEqual(left.holders, right.holders, "A page changed recipients");
  const pages = [];
  for (let k=0; k<left.pages.length; k++) {
    const [x, q, y, w] = pageOf(left.pages[k]);
    const [u, request, v, result] = pageOf(right.pages[k]);
    assert(q === request && y === v && x*y === w && u*v === result);
    if (x === u && w === result) continue;
    const holders = left.holders[k];
    const first = left.entries.map(row => Math.min(...holders.map(h => row[h])));
    pages.push({ author: Math.floor(k/3), slot: k%3+1, q, x: [x,u], w: [w,result],
                 dx: u-x, dw: result-w, holders, first });
  }
  const first = left.entries.map((_, h) =>
    pages.length ? Math.min(...pages.map(page => page.first[h])) : null);
  const sourceSeal = left.entries.map(row => row[home]);
  return { first, sourceSeal, pages };
}

const original = settle();
assert.equal(original.prepared, undefined);
if (seed === 2012) {
  assert.equal(original.digest, "880f3dc88185128da57bf1840065fd5a041c29d7f3bc92e646aee6c09e51d05b");
}
const opening = OPP[original.input[4*home]];
assert.notEqual(opening, original.input[4*home]);
const changed = settle({ [home]: { opening } });
assert.deepEqual(changed.prepared, [{ home, opening }]);
for (const [k, x] of original.input.entries()) {
  assert.equal(changed.input[k], k === 4*home ? opening : x);
}
const result = compare(read(original.files), read(changed.files));
console.log(JSON.stringify({ seed, home, before: original.digest, after: changed.digest, ...result }));
