// Batch of complete small-sphere releases with specified negative opening signs.
import assert from "node:assert/strict";
import { once } from "node:events";
import { setup } from "../janus_turn/collider.mjs";
import { incoming, sharing } from "./sharing.mjs";
import { probes } from "./repair/walk.mjs";

const [root, rule, level = '1'] = process.argv.slice(2);
const coupled = ["echo", "relay", "agreement"].includes(rule);
assert(coupled || ["scatter", "fixed", "reset", "routed", "alternating"].includes(rule));
let instructions = "";
for await (const chunk of process.stdin) instructions += chunk;

const chart = Number(level);
assert(chart === 0 || chart === 1);
const series = JSON.parse(instructions);
const negatives = series.every(([, marks]) => marks === null) ? null : [];
const service = sharing(coupled ? "alternating" : rule, negatives);
if (coupled) {
  service.route = (heard, back, latest, older) => {
    let turns = 0, negatives = 0;
    for (let i = 0; i < heard.length; i++) {
      if (heard[i][0] < 0) turns++;
      if (incoming(heard[i], back[i]) < 0) negatives++;
    }
    if (rule === "agreement") {
      return (turns % 3 || negatives % 2) ? -older : older;
    }
    const change = rule === "echo" && latest !== older;
    return (turns + negatives + Number(change)) % 2 ? -1 : 1;
  };
}
const signVote = coupled || rule === "routed" || rule === "alternating";
if (rule === "reset" || signVote) service.probes = probes;
const run = await setup(root, service);
for (const [seed, marks] of series) {
  if (negatives) {
    assert(marks.every(k => Number.isInteger(k) && k >= 0 && k < (chart ? 240 : 60)));
    assert.equal(new Set(marks).size, marks.length);
    negatives.splice(0, negatives.length, ...marks);
  }
  const line = JSON.stringify(run(chart, seed, 1, -1, signVote ? "signs" : "vote"));
  if (!process.stdout.write(line + "\n")) await once(process.stdout, "drain");
}
