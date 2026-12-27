// Independent global sum over oriented seams, against the local Python relays.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { sha } from "../../janus/pinned.mjs";

const records = JSON.parse(readFileSync(new URL("results.json", import.meta.url), "utf8"));

function instrument({n, across, back}, reflect, traffic, split=false, source=null, passes=0) {
  const prime = passes === 1;
  const spread = passes === 2;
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
  const mean = (v, i) => 30/rings[i].length*rings[i].reduce((a,j) => a+v[j],0);
  const reverse = v => v.map((_, i) => v[opposite(i)]);
  const average = v => {
    const b = reverse(v);
    return b.map((x, i) => mean(v, opposite(i))+mean(b,i)-30*x);
  };
  let values, mark, left, right, base;
  return (r, launch, signs, opening) => {
    const offset = new Int8Array(n);
    if (r < 2) return offset;
    if (r === 2) values = launch;
    if (r === 2 && prime) {
      left = launch.map((s, i) => (3*s+4*opening[i][0]+opening[i][3])/2);
      right = launch;
      values = left.map((v, i) => (v+5)*right[opposite(i)]);
    }
    if (r === 2 && spread) {
      base = launch.map((s, i) => 3*s+3*opening[i][0]+opening[i][3]);
      left = launch.map((s, i) => (s-opening[i][0])/2);
      right = reverse(left);
      values = left.map((v, i) => 3*v+right[i]);
    } else if (r === 4 && spread) {
      values = left.map((_, i) => {
        const j = opposite(i);
        return 91*(mean(left, j)-15*left[j])+mean(right, j)-15*right[j];
      });
    } else if (r === 6 && spread) {
      // Apply the mean of the two opposite maps twice on the original contrast.
      values = average(average(left)).map((v, i) => 225*base[i]+2*v);
    } else if (r === 4 && prime) {
      // Apply the two reflections to the original directed reports separately.
      const reflectAt = (v, i) => mean(v, i)-15*v[i];
      const other = reverse(right);
      values = left.map((_, i) => reflectAt(left, opposite(i))+reflectAt(other, i));
    } else if (r >= 4 && r%2 === 0) {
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
      const start = source?.start ?? 4;
      if (source && (r===start || (r===start+4 && source.withdraw))) {
        const {home, slot} = source;
        if (r===start) mark = signs[home];
        const amount = mark*(r===start ? 2 : -1)*(spread ? 6 : prime ? 3 : 1)*15**(r/2-1);
        values[opposite(3*home+slot)] += amount;
        values[3*home+(slot+2)%3] -= amount;
      }
    }
    const bytes = [];
    const power = Math.floor(r/2)-1;
    const bound = spread ? (power<2 ? [4,4140][power] : 11025*45**(power-2))
                         : prime ? (power ? 6*45**power : 9) : 2*45**power;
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
  checkSource(graphs[1], replay);
  checkPreparation(graphs, replay, 1);
  checkPreparation(graphs, replay, 2);
}

function checkSource(graph, replay) {
  const saved = JSON.parse(readFileSync(new URL("source.json", import.meta.url), "utf8"));
  const traffic = sha();
  const pages = sha();
  for (const [slot, start] of [14900000,14900080,14900160,14900300].entries()) {
    for (let home=0; home<80; home++) {
      const source = {home, slot:Math.min(slot,2), withdraw:slot!==3};
      const balance = instrument(graph, true, traffic, true, source);
      replay(start+home, null, {level:1, hand:"shared", balance, digest:pages});
    }
  }
  assert.equal(pages.digest("hex"), saved.pages);
  assert.equal(traffic.digest("hex"), saved.traffic);
  console.log("Sources", "320 streams and the balance packets checked");
}

function checkPreparation(graphs, replay, passes) {
  const twice = passes === 2;
  const base = twice ? 16700000 : 16500000;
  const file = twice ? "twice.json" : "prepare.json";
  const saved = JSON.parse(readFileSync(new URL(file, import.meta.url), "utf8"));
  for (const [level, graph] of graphs.entries()) {
    const pages = sha(), traffic = sha(), controls = sha();
    const trial = (seed, source=null) => replay(seed, null, {
      level, hand:"shared", balance:instrument(graph, true, traffic, false, source, passes), digest:pages
    });
    for (let j=0; j<(twice && !level ? 4 : 16); j++) {
      const seed = base+level*100+j;
      trial(seed);
      if (j<4 && !twice) {
        // The control receipt lists all relays before all authored pages per launch.
        const words = [];
        replay(seed, null, {
          level, hand:"shared", balance:instrument(graph, true, controls),
          digest:{update:pages => words.push(pages)}
        });
        for (const pages of words) controls.update(pages);
      }
    }
    if (level) {
      const labels = new Int32Array(graph.n*3).fill(-1);
      let n = 0;
      for (let i=0; i<labels.length; i++) {
        if (labels[i]!==-1) continue;
        let j = i;
        do {
          labels[j] = n;
          j = 3*graph.across[j]+(graph.back[j]+1)%3;
        } while (j!==i);
        n++;
      }
      const tree = [];
      for (let slot=0; slot<3; slot++) for (let home=0; home<graph.n; home++) {
        const a = labels[3*home+(slot+1)%3], b = labels[3*home+(slot+2)%3];
        if (a===b) continue;
        tree.push({home, slot});
        for (let i=0; i<labels.length; i++) if (labels[i]===b) labels[i]=a;
      }
      assert.equal(tree.length, 41);
      for (const [k,start] of (twice ? [8,10] : [6,8,10]).entries()) {
        tree.forEach((tap,j) => trial(base+1000+100*k+j, {...tap,start}));
      }
    }
    assert.equal(pages.digest("hex"), saved[level].pages);
    assert.equal(traffic.digest("hex"), saved[level].traffic);
    if (!twice) assert.equal(controls.digest("hex"), saved[level].controls);
    const count = twice ? [4,98] : [20,143];
    console.log("Preparation", passes, "level", level, count[level], "streams checked");
  }
}
