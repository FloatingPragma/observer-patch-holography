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

function play(level,key,bookings,starts=[]) {
  const receipt=saved[key]??saved.refinement[key]??saved.overlap[key];
  const {n,across}=screen(false,level);
  const homes=Array.from({length:n},(_,i)=>i);
  const hash=sha(), records=[];
  assert.equal(bookings.length,receipt.count);
  for(const [i,[initial,launch]] of bookings.entries()) {
    const prefix=homes.map(()=>1);
    let prior, previous;
    for(let r=0;r<=[5,11][level];r++) {
      const seed=receipt.first+Math.floor(i/receipt.repeat)+100000*r;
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
            const openingSigns=records[i];
            const fire=openingSigns[h]===openingSigns[j] ? disagree : prefix[h]!==prefix[j];
            const old=at(r===2?previous:prior,h,k)[0];
            return signed(u,raw[(k+1)%3]*old*(fire?-1:1));
          });
        }
        prepare[h]=entry;
      }
      if(r>1) for(const h of homes) prefix[h]*=parity(previous,h);
      prior=previous;
      previous=check(run({...options,prepare}).files,seed,level);
      hash.update(previous);
      if(!r) records.push(homes.map(h=>parity(previous,h)));
      if(r===1) starts.push(homes.map(h=>parity(previous,h)));
      if(wanted) assert.deepEqual(homes.map(h=>parity(previous,h)),wanted);
    }
  }
  assert.equal(hash.digest("hex"),receipt.pages);
  console.log(key,bookings.length,"page streams checked");
  return records;
}


const ordinary=[];
let initial;
for(const level of [0,1]) {
  const cases=[];
  const addresses=Array.from({length:screen(false,level).n},(_,i)=>i);
  for(const mark of [false,true]) for(const dense of [false,true]) for(const probe of [false,true]) {
    cases.push([addresses.map(h=>h===0&&mark?-1:1),
      addresses.map(h=>(h===0&&probe)||(h%2===1&&dense)?-1:1)]);
  }
  play(level,"launch_contrast"+level,cases);
  const openings=play(level,"ordinary"+level,Array.from({length:16},()=>[]),level?[]:ordinary);
  if(!level) initial=openings;
  for (const [key,index] of [["releases",0],["erased",1]]) {
    const opening=openings[index];
    const launches=opening.map((_,a)=>[opening,opening.map((_,h)=>a===h?-1:1)]);
    play(level,key+level,launches);
  }
}
const homes=Array.from({length:screen(false,1).n},(_,i)=>i);
play(1,"cycle",[12,17,16,14].map(a=>[homes.map(h=>h===0?-1:1), homes.map(h=>h===a?-1:1)]));

const quiet=Array(20).fill(1);
const basis=quiet.map((_,a)=>quiet.map((_,i)=>a===i?-1:1));
const near=Array.from(screen(false,0).across.slice(0,3));
const triple=quiet.map((_,h)=>near.includes(h)?-1:1);
const blocks=[...[...basis,...ordinary,quiet,triple].map(v=>[quiet,v]),...basis.map(v=>[basis[0],v])];
const signs=mask=>quiet.map((_,h)=>(mask>>h)&1?-1:1);
blocks.push([signs(200484),quiet],[signs(200484),signs(455680)]);
const refine=vs=>vs.flatMap(v=>Array(4).fill(v));
for (const [level,key] of ["parents","children"].entries()) {
  play(level,key,level?blocks.map(pair=>pair.map(refine)):blocks);
}
play(1,"matched",ordinary.map((v,i)=>[refine(initial[i]),refine(v)]));

const launches=[];
const fine=play(1,"fine",Array.from({length:24},()=>[]),launches);
const coarse=[];
for(const [i,entry] of fine.entries()) {
  for(const slots of [[3],[0,1,2],[0,1,2,3]]) {
    coarse.push([entry,launches[i]].map(word=>quiet.map((_,h)=>
      slots.reduce((p,k)=>p*word[4*h+k],1))));
  }
}
play(0,"coarse",coarse);
