// Rebuild the contact decisions and turn from the pinned Collider frames and pages.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { pinned, sha } from "../../janus/pinned.mjs";
import { checkRings } from "../ring/collider.mjs";

const root = process.argv[2];
const {OPP, SIDE, pageOf, screen, tape, run} = await pinned(root);
const {TURNS} = await import(pathToFileURL(resolve(root, "janus-tables.js")));
const saved = JSON.parse(readFileSync(new URL("results.json",import.meta.url),"utf8"));
const graphs = [screen(false,0),screen(false,1)];
const at = (data,h,k) => pageOf(data[3*h+k]);
const sign = (p,w) => w === 1 ? p : OPP[p];
const retained = page => sign(page[1],page[3]);
const product = (data,h) => at(data,h,0)[0]*at(data,h,1)[0]*at(data,h,2)[0];
const bit = h => 1n << BigInt(h);
let hash = sha();

// The first oriented face (0,1,2) has executable labels (0,1,7).
const generator = TURNS.find(g => g[0]===0 && g[1]===7);
const step = Array.from({length:12},(_,a)=>{
  const move = TURNS.find(g => g[0]===a);
  return move.map((_,i)=>move[generator[move.indexOf(i)]]);
});

function change(old,h,qs) {
  return qs.reduce((v,q,k)=>v*SIDE[at(old,h,k)[1]][q],1);
}

function replay(start, x=null, {
  limit=3, sender=null, wait=null, paired=false, relay=88-sender, emit=4, hand=null, level=1,
  balance=null, digest=hash
}={}) {
  const {n,across,back} = graphs[level];
  const homes = Array.from({length:n},(_,i)=>i);
  let prev, prior, opening = 0n, due=null;
  const bits = new Uint8Array(3*n);
  const history = [];
  const places = new Uint8Array(n);
  let initial;
  for (let r=0; r<=(level ? 11 : 5); r++) {
    const seed = start+100000*r;
    const options = {level,seeds:[seed],full:true,named:"all",receipts:true};
    const inputs = tape(options,homes);
    const prepare = {};
    const offset = balance?.(r, r===2 ? homes.flatMap(h => [0,1,2].map(k =>
      SIDE[at(initial,h,k)[1]][at(prev,h,k)[1]])) : null,
      r>=4 ? homes.map(h => SIDE[at(prior,h,0)[1]][at(prev,h,0)[1]]) : null,
      r===2 ? homes.flatMap(h => [0,1,2].map(k => at(initial,h,k))) : null);
    if (r && paired) {
      history.push(homes.map(h=>product(prev,h)*change(
        prior ?? prev,h,[0,1,2].map(k=>at(prev,h,k)[1]))));
    }
    for (const h of homes) {
      const {pages,poles,requests} = inputs[h];
      if (!r) {
        const original = pages.reduce((a,b)=>a*b[0],1);
        if (x!==null && (original<0)!==Boolean(x&bit(h))) {
          prepare[h] = {poles:[OPP[poles[0]],null,null]};
        }
        continue;
      }
      let moves = 0;
      const goals = [0,1,2].map(k=>{
        const i = 3*h+k;
        const d = Number(product(prev,h)!==product(prev,across[i]));
        const old = r===1 ? 7*d : bits[i];
        bits[i] = (2*old+d)&7;
        const apply = d ^ Number(old===2 || old===5);
        if (hand) {
          const a = at(prev,h,1)[1];
          const b = hand==="shared" ? at(prev,across[i],1)[1] : at(prev,h,0)[1];
          if (a!==b && a!==OPP[b]) places[h] += apply;
        } else moves += apply;
        return at(prior ?? prev,h,k)[0]*(apply ? -1 : 1);
      });
      const base = hand ? initial : prev;
      const axis = retained(at(base,h,1));
      let p = retained(at(base,h,2));
      const count = hand ? (places[h]+5+(offset?.[h] ?? 0))%5 : moves%(limit+1);
      for (let j=0; j<count; j++) p=step[axis][p];
      const first = p;
      const raw = requests.map((q,k)=>{
        const u = poles[k], a = SIDE[p][u];
        p = sign(q,a*SIDE[q][u]);
        return a;
      });
      prepare[h] = {opening:first,poles:poles.map((u,k)=>sign(u,raw[(k+1)%3]*goals[k]))};
      if (paired) {
        const row = age=>history[Math.max(0,r-1-age)];
        let target = row(1)[h];
        for (const k of [0,1,2]) {
          const j = across[3*h+k];
          const [a,b,c,d] = [3,2,1,0].map(t=>row(t)[h]*row(t)[j]);
          target *= a===c && b!==a ? -d : d;
          if (sender!==null && h===relay && wait!==null && due===null &&
              row(0)[j]!==product(prev,j)) due=r+wait;
        }
        if (sender!==null && ((h===sender && r===emit) || (h===relay && due===r))) {
          target = -target;
        }
        const v = change(prev,h,requests)*goals[0]*goals[1]*goals[2]*target;
        if (v<0) prepare[h].requests = [OPP[requests[0]],null,null];
        continue;
      }
      if (sender!==null && h===88-sender && wait!==null && due===null) {
        const passive = [1,-1,-1,1][(r-1)%4];
        for (const k of [0,1,2]) {
          const j = across[3*h+k];
          if (product(prev,j)!==(opening&bit(j) ? -passive : passive)) due=r+wait;
        }
      }
      if (sender!==null && ((h===sender && r===1) || (h===88-sender && due===r))) {
        const u = prepare[h].poles;
        u[0]=OPP[u[0]];
      }
    }
    const {files} = run({...options,prepare});
    const pages = files.get("pages-"+seed+".bin");
    const inbox = files.get("receipts-"+seed+".bin");
    for (let i=0; i<3*n; i++) {
      for (let j=0; j<3; j++) {
        assert.equal(inbox[3*i+j],j<=back[i] ? pages[3*across[i]+j] : 255);
      }
    }
    if (!r) {
      initial = pages;
      for (const h of homes) if (product(pages,h)<0) opening |= bit(h);
    }
    digest.update(pages);
    prior = prev;
    prev = pages;
  }
  return opening;
}

checkRings(graphs, replay);
if (process.argv[3] === "--rings-only") process.exit(0);

for (let seed=14880000; seed<14880024; seed++) {
  replay(seed,0n);
  for (const limit of [3,0,1]) replay(seed,1n,{limit});
}
for (let i=0; i<8; i++) {
  const seed = 14881000+100*i;
  const x = replay(seed);
  for (let j=1; j<=11; j++) replay(seed+j,j===9 || j===11 ? x^(bit(graphs[1].n)-1n) : x);
}
assert.equal(hash.digest("hex"),saved.pages);
console.log("Fixed questions",saved.count,"authored streams checked");

const transfer = JSON.parse(readFileSync(new URL("transfer.json",import.meta.url),"utf8"));
const triple = 0x1b272eb427b42de42dd1n;
hash = sha();
for (let seed=14883000; seed<14883072; seed++) {
  for (const x of [0x1e242e4e24ee2eb4ed2bn,0x563cb2ec49ada29d4363n,triple,triple^bit(32)]) {
    replay(seed,x);
  }
}
assert.equal(hash.digest("hex"),transfer.pages);
console.log("Shared receipts",4*transfer.repetitions,"authored streams checked");

const echo = JSON.parse(readFileSync(new URL("echo.json",import.meta.url),"utf8"));
const single = 0x1e242e4e24ee2eb4ed2bn;
hash = sha();
for (const sender of [43,45]) replay(14883999,single,{sender});
for (let seed=14884000; seed<14884004; seed++) {
  for (const h of [43,45]) {
    for (const wait of [null,0,1,2]) {
      for (const x of [single,triple]) replay(seed,x,{sender:h,wait});
    }
  }
}
for (let seed=14884100; seed<14884196; seed++) replay(seed,triple,{sender:43,wait:0});
assert.equal(hash.digest("hex"),echo.pages);
console.log("Active returns",echo.count,"authored streams checked");

const paired = JSON.parse(readFileSync(new URL("paired.json",import.meta.url),"utf8"));
const openings = [single,0x563cb2ec49ada29d4363n,triple,triple^bit(32)];
hash = sha();
for (const sender of [43,45]) replay(14884999,single,{sender,paired:true});
for (let seed=14885000; seed<14885003; seed++) {
  for (const x of openings) {
    replay(seed,x,{paired:true});
    for (const h of [43,45]) {
      for (const wait of [null,0,1,2]) replay(seed,x,{sender:h,wait,paired:true});
    }
  }
}
for (let seed=14883000; seed<14883072; seed++) replay(seed,openings[3],{sender:43,wait:2,paired:true});
assert.equal(hash.digest("hex"),paired.pages);
console.log("Paired comparisons",paired.count,"authored streams checked");
hash = sha();
for (let seed=14885000; seed<14885003; seed++) {
  for (const x of openings) replay(seed,x);
}
for (let seed=14883000; seed<14883072; seed++) replay(seed,openings[3]);
assert.equal(hash.digest("hex"),paired.controls);
console.log("84 passive controls checked");

const returns = JSON.parse(readFileSync(new URL("returns.json",import.meta.url),"utf8"));
const routes = [
  [0,1,5,6], [3,4,12,7], [10,8,0,16], [17,11,9,8],
  [26,24,5,28], [38,35,21,32], [51,17,10,19], [72,33,35,54]
];
hash = sha();
for (const [i,[h,short,single,long]] of routes.entries()) {
  for (const seed of [14886000+10*i,14886001+10*i]) {
    for (const wait of [null,0,1,2]) replay(seed,null,{sender:h,wait,paired:true,relay:short});
    for (const relay of [single,long]) replay(seed,null,{sender:h,wait:0,paired:true,relay});
  }
}
assert.equal(hash.digest("hex"),returns.pages);
console.log("96 return streams checked");

const late = JSON.parse(readFileSync(new URL("late.json",import.meta.url),"utf8"));
hash = sha();
for (const x of openings.slice(0,2)) {
  for (let emit=1; emit<=5; emit++) {
    for (let seed=14887000; seed<14887003; seed++) {
      replay(seed,x,{sender:0,wait:2,paired:true,relay:12,emit});
      replay(seed,x,{sender:0,wait:0,paired:true,relay:15,emit});
    }
  }
}
assert.equal(hash.digest("hex"),late.pages);
console.log("60 late controls checked");

const shared = JSON.parse(readFileSync(new URL("shared.json",import.meta.url),"utf8"));
hash = sha();
for (let seed=14888000; seed<14888024; seed++) replay(seed);
for (const hand of ["shared","local"]) {
  for (const [i,x] of shared.matching.openings.entries()) {
    for (let j=0; j<(hand==="shared" ? 60 : 16); j++) replay(14889000+100*i+j,BigInt(x),{hand});
  }
}
for (let seed=14890000; seed<14890032; seed++) replay(seed,null,{hand:"shared"});
for (let seed=14890100; seed<14890108; seed++) {
  replay(seed,openings[3],{hand:"shared"});
  replay(seed,openings[3],{hand:"shared",sender:43,wait:2,paired:true});
}
assert.equal(hash.digest("hex"),shared.pages);
console.log("Shared turns",shared.count,"authored streams checked");

const blind = JSON.parse(readFileSync(new URL("blind.json",import.meta.url),"utf8"));
hash = sha();
for (const [seed,opening,hand] of [
  [14891000,4,"shared"], [14891100,2,"local"], [14891200,5,"shared"], [14891300,3,"shared"]
]) {
  for (let j=0; j<96; j++) {
    replay(seed+j,BigInt(shared.matching.openings[opening]),{sender:43,wait:2,paired:true,hand});
  }
}
assert.equal(hash.digest("hex"),blind.pages);
console.log("384 blind trials checked");

const survey = JSON.parse(readFileSync(new URL("survey.json",import.meta.url),"utf8"));
for (const [level,receipt] of survey.entries()) {
  const hand = "shared";
  const patterns = level ? shared.matching.openings.map(BigInt) :
    [0x13fe0n,0x1d6b8n,0x279d4n,0x2cf1cn,0x4af4an,0x4f0dan];
  hash = sha();
  for (const [i,x] of patterns.entries()) {
    for (let j=0; j<(level ? 24 : 52); j++) replay(14892000+level*1000+100*i+j,x,{hand,level});
  }
  for (let j=0; j<96; j++) replay(14894000+200*level+j,null,{hand,level});
  for (let sender=0; sender<graphs[level].n; sender++) {
    replay(14895000+200*level+sender,null,{hand,level,sender,emit:1,paired:true});
  }
  assert.equal(hash.digest("hex"),receipt.pages);
  console.log("Survey",level,receipt.count,"authored streams checked");
}
