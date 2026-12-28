// Janus Turn on the pinned Collider's complete screens. All ready homes
// advance in parallel, reading only the preceding local entries.
import assert from "node:assert/strict";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { pinned } from "../janus/pinned.mjs";

const size = 1n << 64n;
function isqrt(n) {
  let x = n, y = (x + 1n) / 2n;
  while (y < x) {
    x = y;
    y = (x + n / x) / 2n;
  }
  return x;
}

// floor(2^64 (a +/- sqrt(5)) / d). Negating the irrational root costs one.
const root5 = isqrt(5n * size * size);
function cut(a, sign, d) {
  return (a * size + (sign > 0 ? root5 : -root5 - 1n)) / d;
}
const c = cut(5n, -1, 10n), twice = cut(5n, -1, 5n), half = size / 2n;
function below(ticket, bound) {
  if (ticket === bound && bound !== half && bound !== 0n) {
    throw new Error("Unresolved Janus Turn ticket at an irrational cut");
  }
  return ticket < bound;
}
function draw(rng) {
  rng.bits64();
  return (BigInt(rng.high) << 32n) | BigInt(rng.low);
}
const coin = rng => rng.u32() >>> 31 ? 1 : -1;

// The chart uses only the signed incidence table and opposite pairing.
// Row dot products with the three anchors preserve oriented volume up to
// the positive volume of the anchors. Floating point selects a discrete
// cosine, never the numerical value of a ticket boundary.
function geometry(SIDE, OPP) {
  const parallel = (a, b) => a === b || a === OPP[b];
  const G = SIDE.map((row, i) => row.map((s, j) => parallel(i,j) ? s : s / Math.sqrt(5)));
  const rows = G.map(row => [row[0], row[1], row[4]]);
  function det([a,b,c], [d,e,f], [g,h,i]) {
    return a*(e*i - f*h) - b*(d*i - f*g) + c*(d*h - e*g);
  }
  const scale = Math.sqrt(det(rows[0], rows[1], rows[4]));
  const volume = (i,j,k) => det(rows[i], rows[j], rows[k]) / scale;
  const cos = Math.cos(2*Math.PI/5), sin = Math.sin(2*Math.PI/5);
  const cuts = [[-1, 0n], [1, size]];
  for (const s of [-1, 1]) for (const t of [-1, 1]) {
    cuts.push([(s + t*Math.sqrt(5))/4, cut(BigInt(4+s), t, 8n)]);
  }
  const index = (i,j,k) => 144*i + 12*j + k;
  const turns = new Int8Array(12**3);
  const tilts = [[], [], []];
  for (let p = 0; p < 12; p++) for (let m = 0; m < 12; m++) for (let q = 0; q < 12; q++) {
    const at = index(p,m,q);
    if (!parallel(p,m) && !parallel(m,q) && !parallel(p,q)) {
      const d = volume(p,m,q);
      // Three distinct axes have Gram determinant 2/5 +/- 2/(5 sqrt(5)).
      const squared = 2/5 + 2*G[p][m]*G[m][q]*G[q][p];
      assert(Math.abs(d*d - squared) < 1e-12);
      turns[at] = Math.sign(d);
    }
    if (parallel(p,m) || parallel(m,q)) continue;
    const u = G[p][q] - G[p][m]*G[m][q];
    for (const hand of [-1, 1]) {
      const z = (u*cos + hand*volume(q,m,p)*sin)*5/4;
      const match = cuts.filter(([v]) => Math.abs(z-v) < 1e-12);
      assert.equal(match.length, 1);
      tilts[hand+1][at] = match[0][1];
    }
  }
  return { parallel, turns, tilts, index };
}

export async function setup(root, sharing = null) {
  const { screen, PyRandom, OPP, SIDE } = await pinned(root);
  const { FRAME_L0, FRAME_L1, PULSE } =
    await import(pathToFileURL(resolve(root, "janus-tables.js")));
  const { parallel, turns, tilts, index } = geometry(SIDE, OPP);
  const charts = [FRAME_L0, FRAME_L1].map((frames, level) => {
    const { n, across, back } = screen(false, level);
    const near = Array.from({ length: n }, (_, h) =>
      Object.freeze(Array.from(across.slice(3*h, 3*h+3))));
    const contacts = frames.flatMap(row => row.map(([f,g,u,v]) =>
      ({ out: (60*f+g)*24, into: (60*u+v)*24 })));
    for (const [k, ch] of contacts.entries()) {
      const other = 3*across[k] + back[k];
      assert.equal(across[other], Math.floor(k/3));
      assert.equal(contacts[other].out, ch.into);
    }
    return { n, near: Object.freeze(near), back, contacts };
  });

  function pulse(base, q, sign) {
    const code = 2*q + Number(sign > 0);
    const got = PULSE[base+code];
    if (got !== code) throw new Error("Signed pulse changed in transit");
    return got & 1 ? 1 : -1;
  }
  function service(ch, q, w, y) {
    pulse(ch.into, q, 1);
    const x = pulse(ch.out, q, y*w);
    const b = pulse(ch.out, q, y);
    const verdict = pulse(ch.into, q, x*b);
    return 8*q + 4*(verdict > 0) + 2*(b > 0) + (x > 0);
  }
  // Delta and origin travel in the envelope. Share a frozen word only
  // after checking all three signed pulses of every page on this hop.
  function receive(ch, word) {
    for (let k = 1; k < word.length; k++) {
      const byte = word[k], q = byte >> 3;
      pulse(ch.into, q, byte & 1 ? 1 : -1);
      pulse(ch.into, q, byte & 2 ? 1 : -1);
      pulse(ch.into, q, byte & 4 ? 1 : -1);
    }
    return word;
  }
  const signed = byte => byte & 4 ? byte >> 3 : OPP[byte >> 3];

  function write(h, heard, rng, chart, hand, flip, fixed, votes, history) {
    const { contacts, back } = chart;
    const start = 3*h;
    if (sharing?.compareWord) {
      // A word service sees the same preceding local pages as the ordinary turn.
      const send = (i, q, x, y) => service(contacts[start+i], q, x*y, y);
      return Object.freeze(sharing.compareWord(rng, history.at(-1)?.[0], heard,
        back.slice(start, start+3), send, history.length, history.at(-1)?.[1]));
    }
    if (!heard.length) {
      const word = [0];
      for (let i = 0; i < 3; i++) {
        const q = rng.below12(), w = coin(rng), raw = coin(rng);
        const y = sharing ? sharing.opening(start+i, raw) : raw;
        word.push(service(contacts[start+i], q, start+i === flip ? -w : w, y));
      }
      return Object.freeze(word);
    }
    const p = [];
    let tie = 1;
    for (let i = 0; i < 3; i++) {
      const old = heard[i], k = back[start+i];
      // B from input j leaves on contact j - delta, so invert that permutation.
      const active = old[0] === 0 ? old[1+k] : old[2+2*((k+old[0]+3)%3)];
      p.push(signed(active));
      tie *= active & 2 ? 1 : -1;
    }
    let delta = turns[index(p[0],p[1],p[2])] || tie;
    if (fixed === true) delta = 1;
    if (fixed === "vote" && votes[h]) delta = votes[h];
    if (fixed === "signs") delta = votes[h] || tie;
    if (sharing?.route) {
      delta = sharing.route(heard, back.slice(start, start+3),
        history.at(-1)[0][0] || 1, history.at(-2)?.[0][0] || 1);
    }
    const word = [delta];
    // Reserve all six pages in their original order. A joint service can
    // use signs from different pairs before either partner sees a page.
    const tickets = sharing?.probes ? sharing.probes(rng, OPP) : Array.from({ length: 6 }, () => ({
      q: rng.below12(), bits: rng.u32(), branch: draw(rng), fair: coin(rng), tilt: draw(rng),
    }));
    const signs = tickets.map(({ bits }) => bits >>> 31 ? 1 : -1);
    if (sharing) sharing.assign(heard, back.slice(start, start+3), delta, signs);
    let vote = 0;
    for (let i = 0; i < 3; i++) {
      let m = p[i], flagged = false;
      for (let j = 0; j < 2; j++) {
        const ch = contacts[start + (i + (j ? -delta : delta) + 3)%3];
        const { q, bits, branch, fair, tilt, probe } = tickets[2*i+j];
        const y = signs[2*i+j];
        let w = SIDE[m][q];
        if (probe !== undefined) {
          const u = SIDE[q][probe] === y ? probe : OPP[probe];
          w = SIDE[m][u]*SIDE[q][u];
        } else if (!parallel(m,q)) {
          if (below(branch, c)) {
            w = fair;
            flagged = true;
          } else if (below(branch, twice)) {
            const sense = hand === 2 ? (bits & 0x40000000 ? 1 : -1) : hand;
            const bound = flagged && sense ? tilts[sense+1][index(p[i],m,q)] : half;
            if (bound === undefined) throw new Error("Missing tilt");
            w = below(tilt, bound) ? 1 : -1;
          }
        }
        const page = service(ch, q, w, y);
        word.push(page);
        if (j === 1) vote += fixed === "signs" ? y : (turns[index(signed(page),m,p[i])] || y);
        m = signed(page);
      }
    }
    votes[h] = Math.sign(vote);
    return Object.freeze(word);
  }

  return function settle(level, seed, hand = 1, flip = -1, fixed = false) {
    assert(level === 0 || level === 1);
    assert(Number.isSafeInteger(seed) && [-1,0,1,2].includes(hand));
    assert([false,true,"vote","signs"].includes(fixed));
    const chart = charts[level], { n, near, contacts } = chart;
    assert(Number.isInteger(flip) && flip >= -1 && flip < 3*n);
    const books = near.map(() => []);
    const known = near.map(() => new Array(n));
    const counts = new Uint16Array(n), votes = new Int8Array(n);
    const rng = near.map((_, h) => new PyRandom(`Janus turn/${seed}/${h}`));
    for (let r = 0; ; r++) {
      let stopped = 0;
      for (let h = 0; h < n; h++) {
        const final = counts[h] === n;
        const heard = [], newly = [];
        for (let i = 0; r && i < 3; i++) {
          const ch = contacts[3*h+i];
          const [old, , reports] = books[near[h][i]][r-1];
          heard.push(receive(ch, old));
          for (const [origin, opening] of reports) {
            const copy = receive(ch, opening), prior = known[h][origin];
            if (prior === undefined) {
              known[h][origin] = copy;
              newly.push(Object.freeze([origin, copy]));
            } else if (prior !== copy) {
              assert.deepEqual(prior, copy);
            }
          }
        }
        if (r && !final && !newly.length) throw new Error("No growth before coverage");
        const word = final ? null : write(h, heard, rng[h], chart, hand, flip, fixed, votes, books[h]);
        if (!r) {
          known[h][h] = word;
          newly.push(Object.freeze([h, word]));
        }
        if (final) {
          assert.equal(newly.length, 0);
          stopped++;
        }
        counts[h] += newly.length;
        newly.sort((a,b) => a[0]-b[0]);
        books[h].push(Object.freeze([word, Object.freeze(heard), Object.freeze(newly)]));
      }
      if (stopped) {
        assert.equal(stopped, n);
        for (const book of books) Object.freeze(book);
        return Object.freeze({ near, books: Object.freeze(books) });
      }
    }
  };
}
