// Batch of complete 80-home releases with specified negative opening signs.
import assert from "node:assert/strict";
import { once } from "node:events";
import { setup } from "../janus_turn/collider.mjs";
import { sharing } from "./sharing.mjs";

const [root, rule] = process.argv.slice(2);
assert(["scatter", "fixed"].includes(rule));
let instructions = "";
for await (const chunk of process.stdin) instructions += chunk;

const negatives = [];
const run = await setup(root, sharing(rule, negatives));
for (const [seed, marks] of JSON.parse(instructions)) {
  assert(marks.every(k => Number.isInteger(k) && k >= 0 && k < 240));
  assert.equal(new Set(marks).size, marks.length);
  negatives.splice(0, negatives.length, ...marks);
  const line = JSON.stringify(run(1, seed, 1, -1, "vote"));
  if (!process.stdout.write(line + "\n")) await once(process.stdout, "drain");
}
