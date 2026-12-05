// Acquire matched pilot and sham readings with the Collider's exact face update.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const job = JSON.parse(readFileSync(0, "utf8"));
const reader = resolve(process.argv[2], "docs/LSS/electric-field.js");
const digest = createHash("sha256").update(readFileSync(reader, "utf8").replaceAll("\r\n", "\n")).digest("hex");
assert.equal(digest, job.reader_sha256);
const {ElectricField, rational, showFraction} = await import(pathToFileURL(reader).href);
const histories = {};
for (const [name, extension] of Object.entries(job.extensions)) {
  const edges = job.edges.concat(extension.edges);
  const faces = job.faces.concat(extension.faces);
  histories[name] = {};
  for (const i of [-1, 0, 1]) for (const j of [-1, 0, 1]) {
    const records = {};
    for (const pilot of [0, 1]) {
      const initial = job.field.map((value, k) => value + pilot * job.pilot[k]);
      initial[job.birth_indices[0]] = 3 * i + pilot * job.pilot[job.birth_indices[0]];
      initial[job.birth_indices[1]] = 3 * j + pilot * job.pilot[job.birth_indices[1]];
      initial.push(...extension.references);
      const field = new ElectricField(edges, faces, edges.map(([a,b], k) => [a, b, rational(initial[k])]));
      const trace = [];
      for (let t = 0; t <= job.last; t++) {
        trace.push(job.heads.map(([a, b]) => {
          const v = field.read(a, b);
          assert.deepEqual(field.read(b, a), rational(-v.n, v.d));
          return showFraction(v);
        }));
        if (t < job.last) field.step(rational(1, 3));
      }
      records[pilot ? "pilot" : "sham"] = trace;
    }
    histories[name][[i, j].join(",")] = records;
  }
}
process.stdout.write(JSON.stringify(histories));
