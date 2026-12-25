// Recompute the Janus Echo comparisons through the full Collider Janus service.
// Outer delivery and stopping belong to the Python law. The kernel supplies
// every word, including its pulses, and checks delivery of each batch.
import assert from "node:assert/strict";
import { pinned, sha } from "../janus/pinned.mjs";

const { OPP, SIDE, pageOf, screen, tape, run, wordsOf, journalVersions } = await pinned(process.argv[2]);
const signed = (q,s) => s===1 ? q : OPP[q];
const at = (data,h,i) => pageOf(data[3*h+i]);
function parity(data,h) {
  return at(data,h,0)[0]*at(data,h,1)[0]*at(data,h,2)[0];
}

function orient(level, arm, r, current, previous, older) {
  const {across} = screen(false,level);
  const changes = {};
  if (!r) {
    if (arm==="reverse") changes[0]={poles:[OPP[current[0].poles[0]],null,null]};
    return changes;
  }
  for (const [h,row] of current.entries()) {
    const [,q,,w]=at(previous,h,2);
    const opening=signed(q,w);
    changes[h]={opening};
    if (arm==="free") continue;
    // Calculate which side of each unoriented pole will be used. The
    // retained direction follows from its axis and is orientation blind.
    let p=opening;
    const signs=[];
    for (let k=0;k<3;k++) {
      const u=row.poles[k], b=row.requests[k];
      const x=SIDE[p][u], y=SIDE[b][u];
      signs.push(x);
      p=signed(b,x*y);
    }
    const own=parity(previous,h);
    changes[h].poles=row.poles.map((u,k) => {
      const other=parity(previous,across[3*h+k]);
      const old=at(older ?? previous,h,k)[0];
      const desired=signs[k]*signs[(k+1)%3]*old*(arm==="still" ? 1 : own*other);
      return signs[k]===desired ? u : OPP[u];
    });
  }
  return changes;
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

const results=[];
const clocks = process.argv[3] === "--clocks";
const match = process.argv[3] === "--match";
assert(match || clocks || !process.argv[3]);
for (let level=Number(clocks || match); level<=1; level++) {
  const first=match ? 14389000 : clocks ? 14388000 : 14386000+level*1000;
  const homes=Array.from({length:screen(false,level).n},(_,i)=>i);
  const hashes={};
  for (const arm of ["echo","still","free","reverse"].slice(0, match ? 1 : clocks ? 3 : 4)) {
    const hash=sha();
    for(let k=0;k<(clocks ? 128 : 64);k++) {
      let previous,older;
      for(let r=0;r<=[5,11][level];r++) {
        const seed=first+k+100000*r;
        const options={level,seeds:[seed],full:true,named:"all",receipts:true};
        const prepare=orient(level,arm,r,tape(options,homes),previous,older);
        const {files}=run({...options,prepare});
        older=previous;
        previous=check(files,seed,level);
        hash.update(previous);
      }
    }
    hashes[arm]=hash.digest("hex");
  }
  results.push(hashes);
}
console.log(JSON.stringify(results));
