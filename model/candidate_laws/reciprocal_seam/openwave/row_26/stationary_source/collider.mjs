// Reacquire the exterior histories with the shipped Collider field update.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const job = JSON.parse(readFileSync(0, "utf8"));
const reader = resolve(process.argv[2], "docs/LSS/electric-field.js");
const sha = createHash("sha256")
  .update(readFileSync(reader, "utf8").replaceAll("\r\n", "\n"))
  .digest("hex");
assert.equal(sha, job.reader_sha256);
const { ElectricField, rational, showFraction } = await import(
  pathToFileURL(reader).href
);
const difference = (x, y) =>
  rational(x.n * y.d - y.n * x.d, x.d * y.d);
const circulation = job.emitter.map((owner, i) => [
  owner, job.emitter[(i + 1) % job.emitter.length],
]);

function play(gain, enabled) {
  const faces = job.active.filter(
    (face) => enabled || face.join(",") !== job.reflector.join(","),
  );
  const ramps = job.source.map(([a, b, value]) => {
    const [numerator, denominator = "1"] = value.split("/");
    const n = rational(numerator, denominator);
    return [a, b, rational(BigInt(gain) * n.n, n.d)];
  });
  const arm = new ElectricField(job.edges, faces, ramps);
  for (const [a, b] of circulation) {
    const e = arm.read(a, b);
    arm.write(a, b, rational(e.n + e.d, e.d));
  }
  const result = [];
  for (let t = 0; t <= job.last; t++) {
    result.push(job.outside.map(([a, b]) => arm.read(a, b)));
    if (t < job.last) arm.step(rational(1, 3));
  }
  return result;
}

const blank = play(0, true);
const parked = play(0, false);
for (const n of [-1, 1, 2]) {
  assert.deepEqual(play(n, true), blank);
  assert.deepEqual(play(n, false), parked);
}
const trace = blank.map(([launch, far], t) => [
  showFraction(launch),
  showFraction(far),
  showFraction(difference(launch, parked[t][0])),
]);
assert.deepEqual(trace, job.trace);
process.stdout.write(JSON.stringify({ trace, reader_sha256: sha }));
