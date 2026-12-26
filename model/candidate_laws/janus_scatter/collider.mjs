// Joint signs for Janus Scatter. No route, opening or scatter bit is
// attached to the continuing signal beyond the ordinary Turn word.
import assert from "node:assert/strict";
import { once } from "node:events";
import { setup } from "../janus_turn/collider.mjs";

const sign = page => page & 2 ? 1 : -1;
function incoming(word, slot) {
  if (!word[0]) return sign(word[1+slot]);
  const i = (slot+word[0]+3)%3;
  return sign(word[2+2*i]) * sign(word[1+2*((i+1)%3)]) * sign(word[1+2*((i+2)%3)]);
}

function sharing(rule, mark) {
  return {
    opening(k, raw) {
      if (mark === -2) return raw;
      return k === mark ? -1 : 1;
    },
    assign(heard, back, delta, signs) {
      const u = heard.map((word, i) => incoming(word, back[i]));
      const shift = rule === "fixed" ? 1 : Math.sign(u[0]+u[1]+u[2]);
      for (let i = 0; i < 3; i++) {
        const input = (i-delta-shift+3)%3;
        signs[2*i+1] = u[input] * signs[2*((i+1)%3)] * signs[2*((i+2)%3)];
      }
    },
  };
}

const [root, rule, ...args] = process.argv.slice(2);
assert(["free", "scatter", "fixed"].includes(rule) && args.length === 4);
const [level, first, count, mark] = args.map(Number);
assert(Number.isSafeInteger(count) && count > 0);
assert([-2, -1, 0, 1].includes(mark) && (mark === -2 || rule === "scatter"));
const settle = await setup(root, rule === "free" ? null : sharing(rule, mark));
for (let seed = first; seed < first + count; seed++) {
  const data = settle(level, seed, 1, -1, "vote");
  if (!process.stdout.write(JSON.stringify(data) + "\n")) await once(process.stdout, "drain");
}
