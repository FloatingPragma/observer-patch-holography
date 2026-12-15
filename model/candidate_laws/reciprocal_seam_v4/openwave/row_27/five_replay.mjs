// Independent Level 2 settlement only. Pass the path of a local Collider checkout.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

if (process.argv.length !== 3) throw Error("Usage: node five_replay.mjs <Collider checkout>");
const file = resolve(process.argv[2], "docs/LSS/v4-spheres.js");
const { settleSphere, observerJournal, sphereDigests } = await import(pathToFileURL(file).href);
const holders = [152, 288, 291, 290, 153];
const sphere = settleSphere(2, "2026120113");
const { primary, journal } = await sphereDigests(sphere, observerJournal(sphere));
const all = createHash("sha256");
const rows = new Map();
const bytes = Buffer.alloc(sphere.owners * 2);
for (let i = 0; i < sphere.owners; i++) {
  const { words } = observerJournal(sphere, i);
  assert.equal(words.length, sphere.owners);
  words.forEach((word, j) => bytes.writeUInt16LE(word, j * 2));
  all.update(bytes);
  if (holders.includes(i)) rows.set(i, holders.map(j => words[j]));
}
const triples = a => holders.map(i => Array.from(a.slice(3*i, 3*i+3)));
const report = {
  holders, owners: sphere.owners, primary, journal,
  all_receipts: all.digest("hex"),
  peers: triples(sphere.peers),
  ranks: triples(sphere.ranks),
  first_receipts: holders.map(i => rows.get(i)),
};
const digest = createHash("sha256").update(JSON.stringify(report)).digest("hex");
// test_five_replay.py independently reconstructs this digest from the RER archive.
console.log(JSON.stringify({ digest, ...report }));
assert.equal(digest, "033545ea2311a478f06ee833b178c2d61baf47a5e7a083fe1ad083c1556829a1");
