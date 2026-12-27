// Full Janus v1 settlements. Emit delivered pages or anonymous counts per entry.
import assert from "node:assert/strict";
import { pinned } from "../pinned.mjs";

const [root, firstSeed, count, mode, roster] = process.argv.slice(2);
assert((process.argv.length === 5 || (process.argv.length === 6 && mode === "full")
        || (process.argv.length === 7 && mode === "marks")
        || (process.argv.length <= 7 && mode === "patch"))
       && /^\d+$/.test(firstSeed) && /^\d+$/.test(count),
       "Usage: node books.mjs kernelPath firstSeed count [full | marks roster | patch [roster]]");
const first = Number(firstSeed), size = Number(count);
assert(size > 0 && Number.isSafeInteger(first + size), "Invalid seed range");
const { run, screen, pageOf, wordsOf, journalVersions, digestOfRun, tape, OPP } = await pinned(root);
const level = 1;
const { n, across, back } = screen(false, level);
assert.equal(n, 80);
const countSeals = mode === "marks" || mode === "patch";
// Home 0's predeclared collection-5 bearing through neighbour 4 (PATCH_PLAN.md).
const bearing = new Set([27, 40, 41, 44]);

function sources(list) {
  if (list === "none") return new Set();
  assert(/^\d+(,\d+)*$/.test(list), "Expected comma-separated home numbers or none");
  const homes = list.split(",").map(Number);
  assert(homes.every(h => h < n) && new Set(homes).size === homes.length);
  return new Set(homes);
}

// Only the preparation uses the roster. A fresh seed supplies every request
// and its conditioned probe. Choose p relative to q1, leaving all draws intact.
function settle(seed, marked) {
  const options = { mode: "sphere", level, seeds: [seed], named: "all",
                    full: true, receipts: true };
  const draws = marked && tape(options, Array.from({ length: n }, (_, h) => h));
  if (draws) {
    options.prepare = {};
    for (const { home, requests: [q] } of draws) {
      options.prepare[home] = { opening: marked.has(Number(home)) ? OPP[q] : q };
    }
  }
  const { files, info } = run(options);
  assert.equal(info.delivery, "full");
  assert(info.named.length === n && info.named.every(({ finished }) => finished));
  if (draws) {
    const input = files.get(`opening-${seed}.bin`);
    const pages = files.get(`pages-${seed}.bin`);
    assert.equal(info.prepared.length, n);
    for (const [h, { requests, poles }] of draws.entries()) {
      assert.equal(input[4*h], options.prepare[h].opening);
      for (let k = 0; k < 3; k++) {
        assert.equal(input[4*h + 1 + k], poles[k]);
        assert.equal(pageOf(pages[3*h + k])[1], requests[k]);
      }
    }
  }
  return files;
}

function decode(byte) {
  const [x, q, y, w] = pageOf(byte);
  assert(q < 12 && x*y === w);
  return mode === "full" ? [q, w, x, y] : [q, w];
}

// Each journal lists newly received seals as ranges of author addresses.
// Resolve a seal only when it appears. Check every incoming signed prefix
// against the copy in the corresponding author's seal in this same book.
function finalBook(home, words, pages, receipts) {
  const book = new Array(n);
  const counts = [];
  let bit = 0, selected = 0;
  const flag = mode === "patch" && home === 0;
  const versions = journalVersions(words);
  for (const [i, { version, runs }] of versions.entries()) {
    assert.equal(version, 4 + i);
    assert(runs.length > 0);
    let negatives = 0;
    for (let j = 0; j < runs.length; j += 2) {
      const start = runs[j], end = runs[j+1];
      assert(start < end && end <= n);
      for (let h = start; h < end; h++) {
        assert.equal(book[h], undefined);
        if (!i) assert.equal(h, home);
        book[h] = pages.slice(3*h, 3*h + 3);
        // Count only a fresh author's own first verdict. Incoming prefixes
        // can contain earlier copies, which do not enter this instrument.
        if (countSeals) {
          const negative = Number(decode(book[h][0])[1] < 0);
          negatives += negative;
          if (flag && i === 5 && bearing.has(h)) {
            selected++;
            bit ^= negative;
          }
        }
      }
    }
    if (!i) assert(book[home]);
    counts.push(negatives);
  }
  for (let k = 0; k < 3*n; k++) {
    const own = book[across[k]];
    assert(own && own.length === 3);
    for (let slot = 0; slot <= back[k]; slot++) {
      assert.equal(receipts[3*k + slot], own[slot]);
    }
  }
  if (flag) assert.equal(selected, bearing.size);
  return { book, counts, bit };
}

function read(files, seed) {
  const words = wordsOf(files.get("journals-all.u32"));
  const pages = files.get(`pages-${seed}.bin`);
  const receipts = files.get(`receipts-${seed}.bin`);
  assert.equal(pages.length, 3*n);
  assert.equal(receipts.length, 9*n);
  const readings = [];
  let at = 0, book, bit;
  for (let h = 0; h < n; h++) {
    assert.equal(words[at], h);
    const stop = at + 2 + words[at+1];
    if (countSeals || h === 0 || h === n - 1) {
      const final = finalBook(h, words.subarray(at + 2, stop), pages, receipts);
      if (countSeals) {
        readings.push(final.counts);
        if (h === 0) bit = final.bit;
      } else if (h === 0) book = final.book;
      else assert.deepEqual(final.book, book);
    }
    at = stop;
  }
  assert.equal(at, words.length);
  if (mode === "patch") return [readings, bit];
  if (mode === "marks") return [readings];
  return [book.map(triple => Array.from(triple, decode))];
}

const marked = roster === undefined ? undefined : sources(roster);
for (let seed = first; seed < first + size; seed++) {
  const files = settle(seed, marked);
  const obs = read(files, seed);
  console.log(JSON.stringify([seed, digestOfRun(level, seed, files), ...obs]));
}
