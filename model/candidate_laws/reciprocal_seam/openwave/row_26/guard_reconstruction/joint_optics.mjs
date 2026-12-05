// Acquire outward flux and its facing peer with the native Collider kernel.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
const job = JSON.parse(readFileSync(0, "utf8"));
const dir = resolve(process.argv[2], "docs/LSS");
const file = resolve(dir, "electric-field.js");
const bytes = readFileSync(resolve(dir, "engine/lss.wasm"));
const sha = (data) => createHash("sha256").update(data).digest("hex");
assert.equal(sha(bytes), job.wasm);
assert.equal(
  sha(readFileSync(file, "utf8").replaceAll("\r\n", "\n")),
  job.reader,
);
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const { ElectricField, rational, showFraction } = await import(
  pathToFileURL(file).href
);
function trace(input, mark, live, lag, second) {
  const arm = new ElectricField(
    job.edges,
    live,
    input.field.map(([a, b, v]) => [a, b, rational(v)]),
  );
  const material = new Map(job.edges.flat().map((a) => [BigInt(a), 4]));
  for (const [a, s] of input.stocks) material.set(BigInt(a), s);
  function tour() {
    const ring = job.ring,
      back = new Map(material);
    const pairs = ring.map((u, i) => [u, ring[(i + 1) % ring.length]]);
    function exchange(a, b) {
      arm.compare(kernel, "exchange", material, a, b, 0);
    }
    for (const [a, b] of pairs) exchange(a, b);
    exchange(ring[0], job.reserve);
    for (const [a, b] of [...pairs].reverse()) exchange(b, a);
    exchange(ring[0], job.reserve);
    assert.deepEqual(material, back);
  }
  const rows = [];
  for (let t = 0; t <= job.last; t++) {
    if (mark && (t === 0 || (second && t === 4))) tour();
    rows.push(
      job.heads.map(([a, b]) => {
        const v = arm.read(a, b);
        assert.deepEqual(arm.read(b, a), rational(-v.n, v.d));
        return v;
      }),
    );
    if (t < job.last && !(lag && t === 0)) arm.step(rational(1, 3));
  }
  return rows;
}
const difference = (a, b) =>
  a.map((row, t) =>
    row.map((x, k) => {
      const y = b[t][k];
      return showFraction(rational(x.n * y.d - y.n * x.d, x.d * y.d));
    }),
  );
let first;
const distinct = new Set();
let paired = 0;
for (const arms of job.pairs) {
  let previous;
  for (const input of arms) {
    const data = {};
    for (const [key, live, lag, second] of [
      ["open", job.faces, false, false],
      ["two", job.faces, false, true],
      ["hold", job.faces, true, false],
      ["left", job.faces.filter((_, i) => i !== 1), false, false],
      ["right", job.faces.filter((_, i) => i !== 2), false, false],
      ["far", job.faces.filter((_, i) => i !== 3), false, false],
    ]) {
      const sham = trace(input, false, live, lag, second),
        pilot = trace(input, true, live, lag, second);
      data[key] = difference(pilot, sham);
      if (key === "open")
        data.background = sham.map((row) => row.map(showFraction));
    }
    if (previous) {
      assert.deepEqual(data, previous);
      paired++;
    }
    previous = data;
    distinct.add(JSON.stringify(data.background));
    const { background, ...pulses } = data;
    if (first) assert.deepEqual(pulses, first);
    else first = pulses;
  }
}
process.stdout.write(
  JSON.stringify({
    paired,
    distinct_backgrounds: distinct.size,
    pulses: first,
  }),
);
