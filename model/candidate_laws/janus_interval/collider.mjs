// Independent inputs and replay through the pinned Janus page kernel.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";
import { pinned, sha } from "../janus/pinned.mjs";

const root = process.argv[2];
const {PyRandom, OPP, SIDE, pageOf, screen, tape, run} = await pinned(root);
const {CUT, STRICT} = await import(pathToFileURL(resolve(root, "janus-tables.js")));
const saved = JSON.parse(readFileSync(new URL("results.json", import.meta.url), "utf8"));
const signed = (q,b) => b === 1 ? q : OPP[q];
const at = (data,h,k) => pageOf(data[3*h+k]);
const product = (data,h) => at(data,h,0)[0]*at(data,h,1)[0]*at(data,h,2)[0];

function draw(rng, n) {
  const shift = Math.clz32(n);
  let i;
  do i = rng.u32() >>> shift; while (i >= n);
  return i;
}

function pole(seed,h,k,q) {
  const rng = new PyRandom(`shared probe/${seed}/${h}/${k}`);
  rng.bits64();
  const ticket = (BigInt(rng.high) << 32n) + BigInt(rng.low);
  for (let u=0; u<11; u++) {
    if (ticket < CUT[q][u]) return u;
    if (ticket === CUT[q][u] && STRICT[q][u]) throw Error("Need more pole bits");
  }
  return 11;
}

function step(seed,h,p,odd,control,targets,align=null) {
  const rng = new PyRandom(`interval choice/${seed}/${h}`);
  const first = draw(rng,odd && !control ? 6 : 16) === 0;
  let second;
  if (!odd) second = draw(rng,16) === 0;
  else second = control || first || draw(rng,8) >= 5;
  const entry = {opening:p, requests:[]};
  const poles = [], raw = [];
  for (const [k,same] of [first,second,true].entries()) {
    const menu = Array.from({length:12},(_,i)=>i).filter(i => (i===p || OPP[p]===i) === same);
    const q = menu[draw(new PyRandom(`interval menu/${seed}/${h}/${k}`),menu.length)];
    const u = pole(seed,h,k,q);
    entry.requests.push(align && SIDE[p][q] !== align[k] ? OPP[q] : q);
    poles.push(u);
    raw.push(SIDE[p][u]);
    p = signed(q, SIDE[p][u]*SIDE[q][u]);
  }
  entry.poles = poles.map((u,k) => signed(u,targets[k]*raw[(k+1)%3]));
  return entry;
}

function settle(level,start,arm,hash,mark = h => arm === "source" && h === 0,
                pulse = null, alternate = false, positions = [1], echo = null, wait = 0) {
  const {n,across,back} = screen(false,level);
  const memory = new Int8Array(3*n).fill(1);
  const streak = new Uint8Array(3*n);
  const homes = Array.from({length:n}, (_,i)=>i);
  let prior, previous, opening, due;
  for (let r=0; r<=[5,11][level]; r++) {
    const seed = start + 100000*r;
    const options = {level, seeds:[seed], full:true, named:"all", receipts:true};
    const prepare = {};
    if (!r && ["empty","source","shift","clear","tail"].includes(arm)) {
      const inputs = tape(options,homes);
      for (const h of homes) {
        const {pages,poles} = inputs[h];
        const sign = pages.reduce((x,v) => x*v[0],1);
        if (sign !== (mark(h) ? -1 : 1)) {
          prepare[h] = {poles:[OPP[poles[0]],null,null]};
        }
      }
    }
    if (r) {
      if (r === 1) opening = previous;
      if (echo !== null && due === undefined && [0,1,2].some(k => {
        const peer = across[3*echo+k];
        return product(previous,peer) !== product(opening,peer);
      })) due = r + wait;
      for (const h of homes) {
        const tail = at(previous,h,2);
        const change = [0,1,2].map(k => product(previous,h)*product(previous,across[3*h+k]));
        let align = null;
        if (arm === "clear") {
          align = change.map((c,k) => {
            const count = streak[3*h+k];
            streak[3*h+k] = c === 1 ? 0 : count+1;
            if (count === 0) return -c;
            change[k] = count === 1 ? 1 : -1;
            return count === 1 ? -1 : product(prior,h);
          });
        }
        const targets = change.map((c,k) => {
          if (arm === "tail" || arm === "free-tail") {
            const ix = 3*h+k;
            const word = r === 1 ? (c === -1 ? 7 : 0) : streak[ix];
            streak[ix] = ((word << 1) & 7) | Number(c === -1);
            const echo = word === 2 || word === 5;
            return (echo ? -c : c)*at(prior ?? previous,h,k)[0];
          }
          if (arm === "shift") {
            const j = across[3*h+k];
            const observation = product(opening,h) === product(opening,j) ? previous : prior ?? previous;
            return product(observation,h)*product(observation,j)*at(prior ?? previous,h,k)[0];
          }
          const act = alternate && memory[3*h+k] < 0 ? 1 : c;
          memory[3*h+k] *= c;
          return act*at(prior ?? previous,h,k)[0];
        });
        const odd = change.reduce((a,b) => a*b) === -1;
        prepare[h] = step(seed,h,signed(tail[1],tail[3]),odd,arm==="control",targets,align);
        if ((pulse === h && positions.includes(r)) !== (echo === h && due === r))
          prepare[h].poles[0] = OPP[prepare[h].poles[0]];
      }
    }
    const {files} = run({...options,prepare});
    const pages = files.get("pages-"+seed+".bin");
    const inbox = files.get("receipts-"+seed+".bin");
    for (let k=0; k<3*n; k++) {
      for (let j=0; j<3; j++) {
        assert.equal(inbox[3*k+j], j<=back[k] ? pages[3*across[k]+j] : 255);
      }
    }
    hash.update(pages);
    prior = previous;
    previous = pages;
  }
}

for (const [level,results] of saved.entries()) {
  for (const [arm,receipt] of Object.entries(results)) {
    const hash = sha();
    for (let i=0; i<receipt.count; i++) settle(level,receipt.first+i,arm,hash);
    assert.equal(hash.digest("hex"),receipt.pages);
    console.log(level,arm,receipt.count,"authored streams checked");
  }
}

const series = JSON.parse(readFileSync(new URL("search.json", import.meta.url), "utf8"));
for (const [level,receipt] of series.entries()) {
  const hash = sha();
  const {n} = screen(false,level);
  for (let i=0; i<receipt.count; i++) {
    const seed = receipt.first+i;
    settle(level,seed,"source",hash,h => h === i%(n+1)-1);
    if (i === 1) settle(level,seed,"source",hash,h => h !== 0);
  }
  assert.equal(hash.digest("hex"),receipt.pages);
  console.log(level,"angular search",receipt.count+1,"authored streams checked");
}

const detail = JSON.parse(readFileSync(new URL("patches.json",import.meta.url),"utf8"));
const {across} = screen(false,1);
const d = Array(80).fill(Infinity);
d[0] = 0;
for (let t=0; t<11; t++) {
  for (const [i,j] of across.entries()) {
    if (d[Math.floor(i/3)] === t && d[j] > t) d[j] = t+1;
  }
}
const addresses = d.map((_,i)=>i);
const marks = [[],...addresses.map(i=>[i]),...addresses.map(i=>[i,(i+1)%80])];
for (let t=2; t<=11; t++) marks.push([0,d.indexOf(t)]);
assert.equal(detail.count,marks.length);
const hash = sha();
for (const [i,pair] of marks.entries()) {
  settle(1,detail.first+i,"source",hash,h => pair.includes(h));
}
const twins = addresses.filter(h => (0x9009a9c9a9ca00000n >> BigInt(h)) & 1n);
for (const part of [twins.slice(0,10),twins.slice(10)]) {
  settle(1,detail.twin,"source",hash,h => part.includes(h));
}
assert.equal(hash.digest("hex"),detail.pages);
console.log("Disjoint groups",marks.length+2,"authored streams checked");

const transit = JSON.parse(readFileSync(new URL("transit.json",import.meta.url),"utf8"));
const traceHash = sha();
for (const background of [[],[6,9],[6]]) {
  for (const pulse of [false,true]) {
    settle(1,transit.seed,"source",traceHash,h => background.includes(h) || (pulse && !h));
  }
}
assert.equal(traceHash.digest("hex"),transit.pages);
console.log("Transit",6,"authored streams checked");

const late = JSON.parse(readFileSync(new URL("alternate/results.json",import.meta.url),"utf8"));
const cases = [[0,[21,78]],[3,[7,74]],[3,[11,69]]];
for (const [arm,receipt] of Object.entries(late)) {
  const batch = sha();
  for (const [i,[sender,pair]] of cases.entries()) {
    for (const marks of [[],pair]) {
      for (const pulse of [null,sender]) {
        settle(1,receipt.first+i,"source",batch,h => marks.includes(h),pulse,arm==="alternate");
      }
    }
  }
  assert.equal(batch.digest("hex"),receipt.pages);
  console.log(arm,receipt.count,"late pulse streams checked");
}

const fixed = JSON.parse(readFileSync(new URL("stationary.json",import.meta.url),"utf8"));
const fixedHash = sha();
for (const marks of [[],addresses.filter(i=>i<20 && i%4!==0)]) {
  for (let i=0; i<fixed.count; i++) {
    settle(1,fixed.first+i,"source",fixedHash,h => marks.includes(h));
  }
}
assert.equal(fixedHash.digest("hex"),fixed.pages);
console.log("Fixed profile",2*fixed.count,"authored streams checked");

const paired = JSON.parse(readFileSync(new URL("alternate/paired.json",import.meta.url),"utf8"));
const bit = h => 1n << BigInt(h);
const full = bit(80)-1n;
const start = addresses.filter(h=>h<20 && h%4!==0).reduce((x,h)=>x|bit(h),0n);
let profile = start;
for (const [i,j] of across.entries()) {
  if (start & bit(j)) profile ^= bit(Math.floor(i/3));
}
const eight = [start];
for (const delta of [profile,twins.reduce((x,h)=>x|bit(h),0n),full]) {
  eight.push(...eight.map(x=>x^delta));
}
for (const [arm,receipt] of Object.entries(paired)) {
  const batch = sha();
  for (const x of eight.sort((a,b)=>Math.sign(Number(a-b)))) {
    for (const pulse of [null,67,33]) {
      settle(1,receipt.seed,"source",batch,h=>Boolean(x&bit(h)),pulse,arm==="alternate");
    }
  }
  assert.equal(batch.digest("hex"),receipt.pages);
  console.log(arm,receipt.count,"paired arrival streams checked");
}

const silence = JSON.parse(readFileSync(new URL("alternate/silence.json",import.meta.url),"utf8"));
for (const [arm,receipt] of Object.entries(silence)) {
  const batch = sha();
  const trials = [[0,0n,0,14821000],[1,0n,0,14821001]];
  for (const x of eight) for (const source of [67,33]) trials.push([1,x,source,14821002]);
  for (const [level,x,sender,seed] of trials) {
    for (const positions of [[1],[1,2,3,4,5]]) {
      settle(level,seed,"source",batch,h=>Boolean(x&bit(h)),sender,arm==="alternate",positions);
    }
  }
  assert.equal(batch.digest("hex"),receipt.pages);
  console.log(arm,receipt.count,"pulse train streams checked");
}

const shifted = JSON.parse(readFileSync(new URL("shift/results.json",import.meta.url),"utf8"));
const shiftHash = sha();
for (const [i,x] of eight.entries()) {
  const mark = h => Boolean(x&bit(h));
  settle(1,14822000+i,"shift",shiftHash,mark);
  for (const [s,r] of [[66,54],[54,66],[65,53],[53,65]]) {
    settle(1,14822000+i,"shift",shiftHash,mark,s);
    for (const wait of [0,2]) settle(1,14822000+i,"shift",shiftHash,mark,s,false,[1],r,wait);
    settle(1,14823000+i,"shift",shiftHash,mark,s,false,[1,2,3,4,5]);
  }
}
assert.equal(shiftHash.digest("hex"),shifted.pages);
console.log("Shift",shifted.counts.runs,"authored streams checked");

const clear = JSON.parse(readFileSync(new URL("clearance/results.json",import.meta.url),"utf8"));
const clearHash = sha();
for (const [i,[level,opening]] of [[0,0n],[0,bit(20)-1n],[1,0n],[1,full],[1,start]].entries()) {
  for (const [j,code] of [...addresses.slice(0,32),1,31].entries()) {
    const seed = 14830000+100*i+(j<32 ? j : 40);
    const send = [1,2,3,4,5].filter(p=>code&(1<<(p-1)));
    settle(level,seed,"clear",clearHash,h=>Boolean(opening&bit(h)),0,false,send);
  }
}
assert.equal(clearHash.digest("hex"),clear.pages);
console.log("Clearance",170,"authored streams checked");

const tails = JSON.parse(readFileSync(new URL("tail/results.json",import.meta.url),"utf8"));
const tailHash = sha();
for (const [level,size,marked] of [[0,20,31n],[1,80,start]]) {
  for (const [arm,x] of [["tail",0n],["source",marked],["tail",marked]]) {
    for (let h=0; h<size; h++) {
      for (const t of [1,2]) {
        const seed = 14840000+level*1000+(x ? 300 : 0)+2*h+t;
        settle(level,seed,arm,tailHash,i=>Boolean(x&bit(i)),h,false,[t]);
      }
    }
  }
}
for (const code of addresses.slice(0,32)) {
  const x = start ^ (code&1 ? full : 0n) ^ (code&2 ? 0x9009a9c9a9ca00000n : 0n);
  const send = [1,2,3,4,5].filter(p=>code&(1<<(p-1)));
  settle(1,14843000+code,"tail",tailHash,h=>Boolean(x&bit(h)),27,false,send);
}
for (let seed=14843100; seed<14843116; seed++) {
  settle(1,seed,"tail",tailHash,h=>Boolean(start&bit(h)));
}
assert.equal(tailHash.digest("hex"),tails.pages);
console.log("Pulse contrasts",tails.count,"authored streams checked");

const dynamic = JSON.parse(readFileSync(new URL("tail/changing.json",import.meta.url),"utf8"));
for (const [level,size] of [[0,20],[1,80]]) {
  const digest = sha();
  const base = 14850000+1000*level;
  const homes = addresses.slice(0,size);
  const inputs = tape({level,seeds:[base],full:true,named:"all",receipts:true},homes);
  const x = homes.reduce((a,h)=>inputs[h].pages.reduce((v,p)=>v*p[0],1) < 0 ? a|bit(h) : a,0n);
  settle(level,base,"free-tail",digest);
  for (const sender of homes) for (const t of [2,3]) {
    settle(level,base+8+2*sender+t,"tail",digest,h=>Boolean(x&bit(h)),sender,false,[t]);
  }
  const changes = [0n,bit(size)-1n];
  if (level) changes.push(0x9009a9c9a9ca00000n);
  for (const [i,mask] of changes.entries()) {
    for (const mode of [0,1]) {
      settle(level,base+300+2*i+mode,"tail",digest,h=>Boolean((x^mask)&bit(h)),
             mode ? [7,27][level] : null,false,[1,3,5]);
    }
  }
  assert.equal(digest.digest("hex"),dynamic[level].pages);
  console.log("Changing rates",level,dynamic[level].count,"authored streams checked");
}

const ordinary = JSON.parse(readFileSync(new URL("tail/ordinary.json",import.meta.url),"utf8"));
for (const [level,receipt] of ordinary.entries()) {
  const digest = sha();
  for (let i=0; i<16; i++) settle(level,14860000+1000*level+i,"free-tail",digest);
  for (const x of [0n,BigInt(receipt.second)]) {
    settle(level,14862000+level,"tail",digest,h=>Boolean(x&bit(h)));
  }
  assert.equal(digest.digest("hex"),receipt.pages);
  console.log("Ordinary",level,18,"authored streams checked");
}
const angular = JSON.parse(readFileSync(new URL("tail/angular.json",import.meta.url),"utf8"));
const terminal = sha();
for (let seed=14870000; seed<14870096; seed++) settle(1,seed,"free-tail",terminal);
assert.equal(terminal.digest("hex"),angular.pages);
console.log("Terminal directions",96,"authored streams checked");
