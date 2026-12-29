// Joint signs for Janus Scatter. No route, opening or scatter bit is
// attached to the continuing signal beyond the ordinary Turn word.
import assert from "node:assert/strict";
import { once } from "node:events";
import { setup } from "../janus_turn/collider.mjs";
import { sharing } from "./sharing.mjs";

const [root, rule, ...args] = process.argv.slice(2);
assert(["free", "scatter", "fixed"].includes(rule) && args.length === 4);
const [level, first, count, mark] = args.map(Number);
assert(Number.isSafeInteger(count) && count > 0);
assert([-2, -1, 0, 1].includes(mark) && (mark === -2 || rule === "scatter"));
const negatives = mark === -2 ? null : mark === -1 ? [] : [mark];
const settle = await setup(root, rule === "free" ? null : sharing(rule, negatives));
for (let seed = first; seed < first + count; seed++) {
  const data = settle(level, seed, 1, -1, "vote");
  if (!process.stdout.write(JSON.stringify(data) + "\n")) await once(process.stdout, "drain");
}
