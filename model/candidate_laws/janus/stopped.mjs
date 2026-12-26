// Replay the two stopped books in the pinned Janus v1 Collider.
import assert from "node:assert/strict";
import { pinned, sha } from "./pinned.mjs";

const { run, screen, pageOf, wordsOf, journalVersions, digestOfRun } = await pinned(process.argv[2]);

function book(home, versions, { n, across }, pages, receipts, authors) {
  const seals = new Set(), first = new Map(), rows = [];
  function learn(h, byte) {
    assert(byte < 96);
    if (first.has(h)) assert.equal(first.get(h), byte);
    else first.set(h, byte);
  }
  for (const [r, { version, runs }] of versions.entries()) {
    assert.equal(version, 4+r);
    for (let i = 0; i < runs.length; i += 2) {
      assert(runs[i] < runs[i+1] && runs[i+1] <= n);
      for (let h = runs[i]; h < runs[i+1]; h++) {
        assert(!seals.has(h));
        seals.add(h);
        learn(h, pages[3*h]);
        // Every ordered receipt prefix contains the sender's first page.
        for (let k = 3*h; k < 3*h+3; k++) learn(across[k], receipts[3*k]);
      }
    }
    if (!r) assert(seals.size === 1 && seals.has(home));
    rows.push(authors.map(h => first.has(h) ? Number(pageOf(first.get(h))[2] > 0) : null));
  }
  assert.equal(seals.size, n);
  return rows;
}

function trial(files, seed, chart, A, B, early) {
  const pages = files.get("pages-"+seed+".bin"), receipts = files.get("receipts-"+seed+".bin");
  const words = wordsOf(files.get("journals-all.u32")), books = new Map();
  for (let at = 0; at < words.length; at += 2 + words[at+1]) {
    const home = words[at];
    if (home !== A && home !== B) continue;
    const versions = journalVersions(words.subarray(at+2, at+2+words[at+1]));
    books.set(home, book(home, versions, chart, pages, receipts, [A, 1, B]));
  }
  const a = books.get(A), b = books.get(B);
  const X = a[0][0], [, U, V] = b[0], Y = U ^ V;
  for (const [rows, release] of [[a, [0, early, early+1]], [b, [early+1, 0, 0]]]) {
    rows.forEach((row, r) => {
      assert.deepEqual(row, [X, U, V].map((bit, j) => r >= release[j] ? bit : null));
    });
    assert.deepEqual(rows.at(-1), [X, U, V]);
  }
  assert.equal(a[early][1], U);
  const stop = early+X;
  assert.equal(a[stop][1+X] ^ U, X*Y);
  return Uint8Array.of(X, U, V, stop);
}

function series(level, B, early) {
  const chart = screen(false, level), A = chart.n-1;
  const start = 43840000 + 10000*level, size = 256, counts = Array(8).fill(0);
  const history = sha(), readings = sha();
  for (let seed = start; seed < start+size; seed++) {
    const { files } = run({ level, seeds: [seed], named: "all", full: true, receipts: true });
    history.update(digestOfRun(level, seed, files), "hex");
    const row = trial(files, seed, chart, A, B, early);
    readings.update(row);
    const [X, U, V] = row;
    counts[4*X+2*U+V]++;
  }
  assert(counts.every(c => c > 0));
  return { level, start, size, counts, sha256: history.digest("hex"), readings_sha256: readings.digest("hex") };
}

console.log(JSON.stringify([series(0, 0, 3), series(1, 3, 9)], null, 2));
