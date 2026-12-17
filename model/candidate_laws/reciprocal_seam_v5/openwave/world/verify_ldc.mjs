// Replay the extended local selection through the Collider's Holographic world reader.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { pathToFileURL } from "node:url";
import { resolve } from "node:path";

const source = resolve(process.argv[2] || "../large-defect-collider", "docs/LSS");
const file = source + "/v5-world-model.js";
const { position, recover, validate, lift } = await import(pathToFileURL(file).href);
const sky = JSON.parse(readFileSync(source + "/data/reciprocal_seam_v5/world/sky.json"));
const { anchors, rows, manifest, panel, views } = JSON.parse(readFileSync(0, "utf8"));
assert.deepEqual(anchors, sky.anchors);
assert.deepEqual(panel, sky.panel);
assert.equal(manifest, sky.manifest);
validate({ ...sky, rows });
let matched = 0;
for (const [id, load, counts, slots, point] of rows) {
  const archived = sky.rows.find(row => row[0] === id);
  if (archived) {
    assert.deepEqual(archived, [id, load, counts, slots, point]);
    matched++;
  }
  for (const [j, anchor] of anchors.entries()) {
    for (let chart = 0; chart < 4; chart++) {
      const v = position(point, anchor, chart);
      assert.deepEqual(v, views[chart * 7 + j][id]);
      const x = recover(v, counts[j], j, chart);
      const origin = x.map((q,i) => q + lift(anchor,chart)[i]);
      const all = anchors.map(a => Math.max(...lift(a,chart).map((q,i) => Math.abs(origin[i]-q))));
      assert.deepEqual(all, counts);
    }
  }
}
console.log(JSON.stringify({
  source_sha256: createHash("sha256").update(readFileSync(file)).digest("hex"),
  origins: rows.length, also_in_display: matched,
  inversions: rows.length * 28, verified_counts: rows.length * 196
}));
