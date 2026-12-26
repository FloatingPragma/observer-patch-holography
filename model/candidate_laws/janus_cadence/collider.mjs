// Independent page replay. Compute memory from alternating earlier
// products. No per-contact register or recurrence code is imported.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pinned, sha } from "../janus/pinned.mjs";

const { OPP, SIDE, pageOf, screen, tape, run } = await pinned(process.argv[2]);
const saved = JSON.parse(readFileSync(new URL("results.json", import.meta.url), "utf8"));
const signed = (q, sign) => sign === 1 ? q : OPP[q];
const at = (data, h, k) => pageOf(data[3*h+k]);
const product = (data, h) => at(data,h,0)[0] * at(data,h,1)[0] * at(data,h,2)[0];

function settlement(level, start, opening, launch, peer, wait, hash) {
  const { n, across, back } = screen(false, level);
  const homes = Array.from({length: n}, (_, i) => i);
  const history = [];
  let turn;
  for (let r = 0; r <= [5,11][level]; r++) {
    const seed = start + 100000*r;
    const options = {level, seeds:[seed], full:true, named:"all", receipts:true};
    const inputs = tape(options, homes);
    const prepare = {};
    const wanted = [opening, launch][r];
    const previous = history.at(-1);
    if (r > 2 && wait && turn === undefined && product(previous,peer) < 0) {
      turn = r - 1 + wait;
    }
    for (const h of homes) {
      const {opening: initial, requests, poles} = inputs[h];
      const tail = r && at(previous,h,2);
      let p = r ? signed(tail[1],tail[3]) : initial;
      const entry = {opening:p};
      const raw = poles.map((u,k) => {
        const x = SIDE[p][u], q = requests[k];
        p = signed(q,x*SIDE[q][u]);
        return x;
      });
      if (wanted && raw[0]*raw[1]*raw[2] !== (wanted.includes(h) ? -1 : 1)) {
        entry.poles = [OPP[poles[0]],null,null];
      }
      if (r >= 2) {
        entry.poles = poles.map((u,k) => {
          const j = across[3*h+k];
          const comparison = i => product(history[i],h) * product(history[i],j);
          let sign = comparison(r-1);
          if (comparison(0) < 0) {
            sign = 1;
            for (let i=r-2; i>=1; i-=2) sign *= comparison(i);
          }
          if (r === turn && h === peer && !k) sign *= -1;
          const old = at(history[Math.max(1,r-2)],h,k)[0];
          return signed(u,raw[(k+1)%3]*old*sign);
        });
      }
      prepare[h] = entry;
    }
    const {files} = run({...options, prepare});
    const pages = files.get("pages-"+seed+".bin");
    const inbox = files.get("receipts-"+seed+".bin");
    for (let k=0; k<3*n; k++) {
      for (let j=0; j<3; j++) {
        assert.equal(inbox[3*k+j], j<=back[k] ? pages[3*across[k]+j] : 255);
      }
    }
    if (wanted) assert.deepEqual(homes.filter(h => product(pages,h)<0), wanted);
    hash.update(pages);
    history.push(pages);
  }
  return homes.filter(h => product(history[0],h) < 0);
}

function replay(receipt, bookings, level=1) {
  const hash = sha();
  const openings = [];
  assert.equal(receipt.count, bookings.length);
  for (const [k,[opening,launch,peer,wait]] of bookings.entries()) {
    openings.push(settlement(level,receipt.first+k,opening,launch,peer,wait,hash));
  }
  assert.equal(hash.digest("hex"),receipt.pages);
  console.log(receipt.first, bookings.length, "page streams checked");
  return openings;
}

const A = [3,7,11,15,19,20,22,24,25,32,34,40,41,48,50];
const B = [0,1,2,4,5,6,8,9,10,12,13,14,16,17,18];
const C = [1,2,5,6,9,10,13,14,17,18];
for (const [arm,opening] of Object.entries({plain:[],A,B,C,free:null})) {
  replay(saved.clocks[arm],Array(32).fill([opening]));
}
for (const [arm,opening] of Object.entries({A,B})) {
  replay(saved.passive[arm],Array.from({length:80}, (_,h) => [opening,[h]]));
  const tests = [];
  for (const [h,j] of [[20,23],[23,20]]) {
    for (const launch of [[h],[]]) {
      for (const wait of [0,1,2]) tests.push([opening,launch,j,wait]);
    }
  }
  replay(saved.active[arm],tests);
}
const small = replay(saved.small,Array(16).fill([]),0);

const restricted = JSON.parse(readFileSync(new URL("restricted.json", import.meta.url), "utf8"));
const selected = [1,2,31,39,42,43,48,54,57,59,62,70,71,75];
replay(restricted,[A,B,[]].map(opening => [opening,selected]));

const turns = JSON.parse(readFileSync(new URL("turns.json", import.meta.url), "utf8"));
for (const [arm,opening] of Object.entries({A,B})) {
  const starts = Array.from({length:8}, (_,i) => [opening,[28,36,37].filter((h,k) => i>>k & 1)]);
  replay(turns[arm],starts);
}

const blind = [];
for (const [h,j] of [[20,23],[23,20]]) {
  blind.push([A,[h]]);
  for (let t=5; t<=8; t++) {
    blind.push([A,[h],j,t-4],[B,[h],j,t-2]);
  }
}
replay(JSON.parse(readFileSync(new URL("delay.json", import.meta.url), "utf8")),blind);

const pilot = JSON.parse(readFileSync(new URL("pilot.json", import.meta.url), "utf8"));
const ordinary = replay(pilot.pilot,Array(16).fill([]));
const releases = [];
for (const [i,opening] of ordinary.entries()) {
  const [a,b] = [[0,3],[20,23],[58,59],[1,6]][i%4];
  for (const [h,j] of [[a,b],[b,a]]) {
    const wait = 1 + (7*(releases.length/2)+3)%5;
    releases.push([opening,[h]],[opening,[h],j,wait]);
  }
}
replay(pilot.release,releases);

const calibration = JSON.parse(readFileSync(new URL("calibration.json", import.meta.url), "utf8"));
for (const [level, starts] of [small,ordinary].entries()) {
  const {across} = screen(false,level);
  const labels = calibration[level].labels;
  for (const [h,v] of labels.entries()) {
    const star = [v,...Array.from(across.slice(3*h,3*h+3),j => labels[j])];
    assert.equal(new Set(star).size,4);
    assert.notEqual(star.reduce((a,b) => a^b),0);
  }
  const tests = [];
  for (const [i,opening] of starts.entries()) {
    for (const bit of [1,2,4]) {
      tests.push([opening,labels.flatMap((v,h) => v&bit ? [h] : [])]);
    }
    const h = level ? 58 : 0;
    tests.push([opening,[h]],[opening,[h],across[3*h],level ? 1+i%5 : 1]);
  }
  replay(calibration[level],tests,level);
}
