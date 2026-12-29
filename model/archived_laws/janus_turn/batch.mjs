// Stream complete journals in booking order, without revealing any private draw.
import assert from "node:assert/strict";
import { once } from "node:events";
import { setup } from "./collider.mjs";

const [root, ...args] = process.argv.slice(2);
assert.equal(args.length, 6);
const [level, start, count, hand, flip] = args.slice(0, 5).map(Number);
const route = { vote: "vote", det: false, fixed: true }[args[5]];
assert(route !== undefined && Number.isSafeInteger(count) && count > 0);
const run = await setup(root);
for (let seed = start; seed < start + count; seed++) {
  const line = JSON.stringify(run(level, seed, hand, flip, route));
  if (!process.stdout.write(line + "\n")) await once(process.stdout, "drain");
}
