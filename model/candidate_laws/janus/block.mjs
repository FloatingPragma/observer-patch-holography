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
const { PyRandom, run, tape, digestOfRun, journalVersions, wordsOf, pageOf } = await import(file("janus.js"));
const { SIDE, OPP, CUT, STRICT } = await import(file("janus-tables.js"));
const homes = Array.from({ length: 20 }, (_, h) => h);
const axis = (p) => Math.min(p, OPP[p]);

function word(rng) {
  rng.bits64();
  return (BigInt(rng.high) << 32n) + BigInt(rng.low);
}

function mask(seed, block) {
  const rng = new PyRandom("Janus block sign/" + seed + "/" + block);
  const slot = rng.u32() >>> 30;
  const n = word(rng);
  const size = 1n << 64n;
  const low = (k) => 2n*k <= size || 5n*(2n*k-size)**2n < 4n*size**2n;
  assert.equal(low(n), low(n+1n), "Mask requires a longer ticket");
  return [0,1,2,3].map((j) => (j === slot ? -1 : 1) * (low(n) ? 1 : -1));
}

function probe(seed, h, target) {
  const rng = new PyRandom("Janus block probe/" + seed + "/" + h);
  for (;;) {
    const n = word(rng);
    let u = 0;
    while (u < 11 && n >= CUT[1][u]) {
      assert(n !== CUT[1][u] || !STRICT[1][u], "Probe requires a longer ticket");
      u++;
    }
    if (SIDE[0][u]*SIDE[1][u] === target) return u;
  }
}

const masked = (arm) => ["masked","shared","private"].includes(arm);
function flip(seed, arm, group) {
  if (arm !== "private") return 1;
  return new PyRandom("Janus block orientation/" + seed + "/" + group).u32() >>> 31 ? 1 : -1;
}

function prepare(settings, arm, pattern) {
  const input = homes.map((h) => ({ opening: pattern[h % 4] * flip(settings.seeds[0],arm,h >> 2) === 1 ? 0 : 3 }));
  if (arm !== "ordinary") {
    for (const row of input) row.requests = [1, null, null];
  }
  if (masked(arm)) {
    const [seed] = settings.seeds;
    for (let h = 0; h < 20; h += 4) {
      mask(seed, h/4).forEach((z, j) => {
        input[h+j].poles = [probe(seed, h+j, z), null, null];
      });
    }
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

function delivered(files, seed, slot = 0) {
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
          for (let i = runs[j]; i < runs[j + 1]; ++i) held.set(i, pageOf(pages[3 * i + slot]));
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
  let later = 0;
  const cross = [0,0];
  const totals = count(), oblique = count(), history = sha();
  for (let k = 0; k < 1024; ++k) {
    const seed = first + k, partition = (k >> 1) & 1;
    const pattern = (partition ? [1,-1,1,-1] : [1,1,-1,-1]).map((v) => k & 1 ? -v : v);
    const settings = { level: 0, full: true, named: "all", receipts: true, seeds: [seed] };
    const { files } = run({ ...settings, prepare: prepare(settings, arm, pattern) });
    history.update(digestOfRun(0, seed, files), "hex");
    const rows = delivered(files, seed);
    if (masked(arm)) {
      const responses = delivered(files, seed, 1).map(([,q,,w]) => SIDE[1][q]*w);
      for (const i of [0,8]) {
        cross[0] += Number(rows[i][3]*rows[i+5][3] === pattern[0]*pattern[1]);
        cross[1] += Number(responses[i]*responses[i+5] === pattern[0]*pattern[1]);
      }
      for (let i = 0; i < 20; i += 4) {
        later += Number(responses[i]*responses[i+1] === pattern[0]*pattern[1]);
      }
    }
    for (let i = 0; i < 20; i += 4) {
      const group = rows.slice(i, i + 4);
      record(totals, group, partition, pattern.map((v) => v * flip(seed,arm,i/4)));
      if (arm === "ordinary" && group.every(([, q]) => axis(q) !== 0)) {
        record(oblique, group, partition, pattern);
      }
    }
  }
  return { first, screens: 1024, sha256: history.digest("hex"), totals,
    ...(arm === "ordinary" ? { oblique } : {}), ...(masked(arm) ? { later, cross } : {}) };
}

console.log(JSON.stringify({
  ordinary: experiment("ordinary", 14230000),
  request: experiment("request", 14232000),
  calibrated: experiment("calibrated", 14234000),
  masked: experiment("masked", 14236000),
  shared: experiment("shared", 14238000),
  private: experiment("private", 14240000),
}, null, 2));
