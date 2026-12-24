// Run from OPH with the pinned Collider docs/kernel directory as the argument.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const root = process.argv[2];
assert(root, "Pass the Janus kernel directory");
const file = (name) => pathToFileURL(resolve(root, name));
const sha = () => createHash("sha256");
for (const [name, hash] of Object.entries({
  "janus.js": "c704656c971ab0d8644de8c73f561490156d547dad3c127a3d780d65a488d690",
  "janus-tables.js": "7504a9cccfa87ec1d8b12d1415e15e4edd4d8c2ddbed47b585fab2fc1fcd00db",
  "sha256.js": "ef4767078c3ed843526094d4fc6799e400c84baeeee7c618ce22ce87ad2e5654",
})) {
  const data = readFileSync(file(name), "utf8").replaceAll("\r\n", "\n");
  assert.equal(sha().update(data).digest("hex"), hash);
}
const { run, tape, digestOfRun, journalVersions, wordsOf, pageOf } = await import(file("janus.js"));
const { SIDE, OPP } = await import(file("janus-tables.js"));
const homes = Array.from({ length: 20 }, (_, h) => h);
const axis = (p) => Math.min(p, OPP[p]);

function prepare(settings, arm, pattern) {
  const input = homes.map((h) => ({ opening: pattern[h % 4] === 1 ? 0 : 3 }));
  if (arm !== "ordinary") {
    for (const row of input) row.requests = [1, null, null];
  }
  if (arm === "calibrated") {
    // At this pin a replacement request leaves the original pole untouched.
    for (const home of tape(settings, homes)) {
      const q = axis(home.requests[0]), p = home.poles[0];
      const a = axis(p);
      const b = a === q ? 1 : a === 1 ? q : a;
      input[Number(home.home)].poles = [p === a ? b : OPP[b], null, null];
    }
  }
  return Object.fromEntries(input.entries());
}

function delivered(files, seed) {
  const words = wordsOf(files.get("journals-all.u32"));
  const pages = files.get("pages-" + seed + ".bin");
  let at = 0;
  const readings = [];
  for (const h of homes) {
    assert.equal(words[at], h);
    const stop = at + 2 + words[at + 1];
    if (h === 0 || h === 19) {
      const held = new Map();
      for (const { runs } of journalVersions(words.subarray(at + 2, stop))) {
        for (let j = 0; j < runs.length; j += 2) {
          for (let i = runs[j]; i < runs[j + 1]; ++i) held.set(i, pageOf(pages[3 * i]));
        }
      }
      assert.equal(held.size, 20);
      readings.push(homes.map((i) => held.get(i)));
    }
    at = stop;
  }
  assert.deepEqual(readings[0], readings[1]);
  return readings[0];
}

function count() {
  return { products: 0, correct: 0, parity: 0, histogram: [Array(16).fill(0), Array(16).fill(0)] };
}

function record(row, pages, partition, pattern) {
  const values = pages.map(([, q, , w]) => SIDE[0][q] * w);
  const index = values.reduce((x, v) => 2 * x + Number(v < 0), 0);
  row.histogram[partition][index]++;
  row.correct += Number(values[0] * values[1] === pattern[0] * pattern[1]);
  row.parity += values.reduce((a, b) => a * b);
  row.products += values.reduce((s, v, j) => s + v * pattern[j], 0);
}

function experiment(arm, first) {
  const totals = count(), oblique = count(), history = sha();
  for (let k = 0; k < 1024; ++k) {
    const seed = first + k, partition = (k >> 1) & 1;
    const pattern = (partition ? [1,-1,1,-1] : [1,1,-1,-1]).map((v) => k & 1 ? -v : v);
    const settings = { level: 0, full: true, named: "all", receipts: true, seeds: [seed] };
    const { files } = run({ ...settings, prepare: prepare(settings, arm, pattern) });
    history.update(digestOfRun(0, seed, files), "hex");
    const rows = delivered(files, seed);
    for (let i = 0; i < 20; i += 4) {
      const group = rows.slice(i, i + 4);
      record(totals, group, partition, pattern);
      if (arm === "ordinary" && group.every(([, q]) => axis(q) !== 0)) {
        record(oblique, group, partition, pattern);
      }
    }
  }
  return { first, screens: 1024, sha256: history.digest("hex"), totals,
    ...(arm === "ordinary" ? { oblique } : {}) };
}

console.log(JSON.stringify({
  ordinary: experiment("ordinary", 14230000),
  request: experiment("request", 14232000),
  calibrated: experiment("calibrated", 14234000),
}, null, 2));
