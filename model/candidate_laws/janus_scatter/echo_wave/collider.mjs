// Independent Janus Scatter echo service on the full Collider contact tables.
import assert from "node:assert/strict";
import { once } from "node:events";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { pinned } from "../../janus/pinned.mjs";
import { setup } from "../../janus_turn/collider.mjs";

const [root, ...args] = process.argv.slice(2);
const [level, start, count, mode] = args.map(Number);
assert([0, 1, 2].includes(mode));
const literal = mode === 1;
const { SIDE, OPP } = await pinned(root);
const { CUT, STRICT } = await import(pathToFileURL(resolve(root, "janus-tables.js")));
const A = 0, B = 1;
assert(SIDE[A][B] === 1 && OPP[A] !== B);
const slots = [0, 1, 2];
const y = p => p & 2 ? 1 : -1;
const w = p => p & 4 ? 1 : -1;
const distinct = pages => {
  const signs = pages.map(y);
  return signs.findIndex((s, i) => s !== signs[(i+1)%3] && s !== signs[(i+2)%3]);
};

function author(reverse, arm) {
  return (rng, old, heard, back, send, entry, previous) => {
    function compare(i, axis, sign, q) {
      rng.bits64();
      const ticket = BigInt(rng.high) * 4294967296n + BigInt(rng.low);
      let u = 0;
      while (u < 11 && ticket >= CUT[q][u]) {
        if (STRICT[q][u] && ticket === CUT[q][u]) throw new Error("Unresolved Janus cut");
        u++;
      }
      const p = sign > 0 ? axis : OPP[axis];
      return send(i, q, SIDE[p][u], SIDE[q][u]);
    }
    if (!old) {
      return [0, ...slots.map(i => compare(i, A, (rng.u32() >>> 31) ? 1 : -1, A))];
    }
    const input = heard.map((word, i) => word.at(back[i]-3));
    let k = distinct(old.slice(-3));
    if (k < 0) k = Math.max(0, distinct(input));
    const out = slots.map(i => compare(i, A, w(input[i]), B));
    const echo = slots.map(i => compare(i, B, w(out[i]), A));
    const reference = w(input[k])*(literal ? w(out[k]) : 1);
    const failed = reference !== w(echo[k]);
    const reflect = failed && y(out[k]) === y(echo[k]);
    const payload = [];
    const flip = arm === "live" && (entry === 4 || entry === 5)
      ? y(out[(k+1)%3]) < 0 : reverse;
    for (const i of slots) {
      const j = reflect ? i : (i+y(out[k])+3)%3;
      const s = reflect && flip ? -w(input[i]) : w(input[i]);
      payload[j] = s;
    }
    if ((arm === "live" || arm === "fixed") && (entry === 2 || entry === 3)) {
      const firstReturn = (entry === 2 ? heard : previous)[0];
      if (y(firstReturn[1+back[0]]) === (entry === 2 ? 1 : -1)) {
        const free = (k+1)%3;
        payload[0] *= y(out[free]);
        payload[1] *= y(echo[free]);
        payload[2] *= y(out[(free+1)%3]);
      }
    }
    return [1, ...out, ...echo, ...slots.map(i => compare(i, A, payload[i], A))];
  };
}
const settings = mode === 2 ? [[true, "live"], [true, "fixed"], [true, "sham"]]
                            : [[true, null], [false, null]];
const arms = await Promise.all(settings.map(([reverse, arm]) =>
  setup(root, {compareWord: author(reverse, arm)})));
for (let seed = start; seed < start+count; seed++) {
  for (const settle of arms) {
    const {books} = settle(level, seed);
    if (!process.stdout.write(JSON.stringify(books)+"\n")) await once(process.stdout, "drain");
  }
}
