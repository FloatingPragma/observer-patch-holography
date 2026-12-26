// Independent global sum over oriented seams, against the local Python relays.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { sha } from "../../janus/pinned.mjs";

const records = JSON.parse(readFileSync(new URL("results.json", import.meta.url), "utf8"));

function instrument({n, across, back}, reflect, traffic, split=false) {
  const opposite = i => 3*across[i]+back[i];
  const move = (i, k) => i-i%3+(i+k)%3;
  const next = i => move(opposite(i), 1);
  const prev = i => opposite(move(i, 2));
  const rings = Array.from({length:3*n}, (_, i) => {
    const row = [i];
    for (let j=next(i); j!==i; j=next(j)) {
      assert(row.length < 6);
      row.push(j);
    }
    assert(row.length >= 5);
    return row;
  });
  const history = [];
  let values;
  return (r, launch) => {
    const offset = new Int8Array(n);
    if (r < 2) return offset;
    if (r === 2) values = launch;
    if (r >= 4 && r%2 === 0) {
      const total = rings.map(row => row.reduce((a,j) => a+values[j], 0));
      history.push(total);
      // Only the first return is visible before the final (reply-free) receipt.
      assert(r <= 10);
      const read = i => 2*total[i]+(split && r>=8 ? 225*history.at(-3)[i] : 0);
      for (let i=0; i<3*n; i+=3) {
        offset[i/3] = Math.sign(read(i)*rings[i+1].length-read(i+1)*rings[i].length);
      }
      values = values.map((_, i) => {
        const j = opposite(i);
        return reflect ? 30/rings[j].length*total[j]-15*values[j] : 15*values[j];
      });
    }
    const bytes = [];
    const bound = 45**(Math.floor(r/2)-1);
    for (let i=0; i<3*n; i++) {
      for (const k of (r%2 ? [prev(prev(i)), next(i)] : [prev(i),i])) {
        const v = values[k];
        assert(Number.isSafeInteger(v) && Math.abs(v)<=bound);
        for (let d=1; d<=bound; d*=12) bytes.push(Math.floor(Math.abs(v)/d)%12+12*(v<0));
      }
    }
    traffic.update(Uint8Array.from(bytes));
    return offset;
  };
}

export function checkRings(graphs, replay) {
  for (const [level, saved] of records.entries()) {
    const start = 14896000+1000*level;
    const traffic = sha();
    const pages = sha();
    const passive = sha();
    for (const reflect of [true,false]) {
      for (let i=0; i<(reflect ? 32 : 8); i++) {
        const balance = instrument(graphs[level], reflect, traffic);
        replay(start+i, null, {level, hand:"shared", balance, digest:pages});
      }
    }
    for (let i=0; i<8; i++) replay(start+i, null, {level, hand:"shared", digest:passive});
    assert.equal(pages.digest("hex"), saved.pages);
    assert.equal(passive.digest("hex"), saved.passive);
    assert.equal(traffic.digest("hex"), saved.traffic);
    console.log("Ring comparison", level, "48 streams and the balance packets checked");
  }
  const memory = JSON.parse(readFileSync(new URL("memory.json", import.meta.url), "utf8"));
  const traffic = sha();
  const pages = sha();
  for (let i=0; i<48; i++) {
    for (const split of i<8 ? [true,false] : [true]) {
      const balance = instrument(graphs[1], true, traffic, split);
      replay(14898000+i, null, {level:1, hand:"shared", balance, digest:pages});
    }
  }
  assert.equal(pages.digest("hex"), memory.pages);
  assert.equal(traffic.digest("hex"), memory.traffic);
  console.log("Memory", "56 streams and the balance packets checked");
}
