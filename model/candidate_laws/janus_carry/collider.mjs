// Independent replay using cumulative home signs instead of edge counters.
// The kernel settles each three-page batch. Python also checks outer delivery.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pinned, sha } from "../janus/pinned.mjs";

const { OPP, SIDE, pageOf, screen, tape, run, wordsOf, journalVersions } = await pinned(process.argv[2]);
const saved = JSON.parse(readFileSync(new URL("results.json", import.meta.url), "utf8"));
const signed = (q,s) => s===1 ? q : OPP[q];
const at = (data,h,i) => pageOf(data[3*h+i]);
function parity(data,h) {
  return at(data,h,0)[0]*at(data,h,1)[0]*at(data,h,2)[0];
}

function check(files, seed, level) {
  const {n,across,back}=screen(false,level);
  const pages=files.get("pages-"+seed+".bin");
  const inbox=files.get("receipts-"+seed+".bin");
  const log=wordsOf(files.get("journals-all.u32"));
  let offset=0;
  for(let h=0;h<n;h++) {
    assert.equal(log[offset],h);
    const stop=offset+2+log[offset+1];
    const v=journalVersions(log.subarray(offset+2,stop))[1];
    offset=stop;
    assert.equal(v.version,5);
    const near=[];
    for(let i=0;i<v.runs.length;i+=2) {
      for(let j=v.runs[i];j<v.runs[i+1];j++) near.push(j);
    }
    assert.equal(near.length,3);
    for(let k=3*h;k<3*h+3;k++) {
      assert(near.includes(across[k]));
      for(let i=0;i<3;i++) {
        assert.equal(inbox[3*k+i],i<=back[k]?pages[3*across[k]+i]:255);
      }
    }
  }
  assert.equal(offset,log.length);
  return pages;
}

function play(level,key,bookings) {
  const {n,across}=screen(false,level);
  const homes=Array.from({length:n},(_,i)=>i);
  const hash=sha(), records=[];
  assert.equal(bookings.length,saved[key].count);
  for(const [i,[initial,launch,immediate]] of bookings.entries()) {
    const prefix=homes.map(()=>1);
    let prior, previous;
    for(let r=0;r<=[5,11][level];r++) {
      const seed=saved[key].first+i+100000*r;
      const options={level,seeds:[seed],full:true,named:"all",receipts:true};
      const inputs=tape(options,homes);
      const prepare={};
      const wanted=[initial,launch][r];
      for(const h of homes) {
        const {opening,requests,poles}=inputs[h];
        const tail=r && at(previous,h,2);
        let p=r?signed(tail[1],tail[3]):opening;
        const entry={opening:p};
        const raw=poles.map((u,k)=>{
          const x=SIDE[p][u], q=requests[k];
          p=signed(q,x*SIDE[q][u]);
          return x;
        });
        if(wanted && raw[0]*raw[1]*raw[2]!==wanted[h]) {
          entry.poles=[OPP[poles[0]],null,null];
        }
        if(r>=2) {
          entry.poles=poles.map((u,k)=>{
            const j=across[3*h+k];
            const disagree=parity(previous,h)!==parity(previous,j);
            const fire=disagree && (immediate || prefix[h]!==prefix[j]);
            const old=at(r===2?previous:prior,h,k)[0];
            return signed(u,raw[(k+1)%3]*old*(fire?-1:1));
          });
        }
        prepare[h]=entry;
      }
      if(r) for(const h of homes) prefix[h]*=parity(previous,h);
      prior=previous;
      previous=check(run({...options,prepare}).files,seed,level);
      hash.update(previous);
      if(!r) records.push(homes.map(h=>parity(previous,h)));
      if(wanted) assert.deepEqual(homes.map(h=>parity(previous,h)),wanted);
    }
  }
  assert.equal(hash.digest("hex"),saved[key].pages);
  console.log(key,bookings.length,"page streams checked");
  return records;
}

for(const level of [0,1]) {
  const src=play(level,"ordinary"+level,Array.from({length:32},()=>[]));
  const probes=[];
  for(const u of src.slice(0,4)) {
    for(const a of saved["probes"+level].senders) {
      const sign=u.map((_,h)=>a===h?-1:1);
      probes.push([u,sign],[u.map((v,h)=>v*sign[h]),sign]);
    }
  }
  play(level,"probes"+level,probes);
}

const {n,across}=screen(false,1);
const homes=Array.from({length:n},(_,i)=>i);
const edge=i=>Array.from(across.slice(3*i,3*i+3));
const two=(i,j)=>i!==j && edge(i).some(k=>edge(k).includes(j));
const cases=[];
for(const m of [0,3,76,79]) {
  const members=new Set();
  for(const a of edge(m)) for(const b of edge(m)) if(a!==b) {
    const other=homes.filter(x=>x!==m && !edge(m).includes(x));
    for(const x of other) if(two(x,b)) for(const y of other) if(two(y,a) && two(x,y)) {
      for(const h of [a,x,b,y]) members.add(h);
    }
  }
  for(const a of homes.filter(x=>members.has(x))) {
    for(const immediate of [false,true]) for(const mark of [-1,m]) {
      cases.push([homes.map(h=>h===mark?-1:1), homes.map(h=>h===a?-1:1),immediate]);
    }
  }
}
play(1,"positions",cases);

// Transport the four terminals by the cyclic order on the kernel graph.
const cycle=[];
function add(mark,terminals) {
  for(const a of terminals) cycle.push([homes.map(h=>h===mark?-1:1), homes.map(h=>h===a?-1:1)]);
}
const ring=[12,17,16,14];
add(-1,ring);
for(const mark of homes) for(const first of edge(mark)) {
  const img=new Map([[0,mark],[edge(0)[0],first]]);
  let ok=true;
  for(const [x,y] of img) {
    const source=edge(x), target=edge(y);
    const anchor=source.find(j=>img.has(j));
    const shift=target.indexOf(img.get(anchor))-source.indexOf(anchor);
    for(const [i,j] of source.entries()) {
      const k=target[(i+shift+3)%3];
      if(img.has(j) && img.get(j)!==k) ok=false;
      img.set(j,k);
    }
    if(!ok) break;
  }
  if(ok && new Set(img.values()).size===n) add(mark,ring.map(h=>img.get(h)));
}
play(1,"cycle",cycle);
