// Independent replay using determinants and cumulative sign products.
// The kernel settles each three-page batch. Python also checks outer delivery.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { pinned, sha } from "../janus/pinned.mjs";

const { OPP, SIDE, pageOf, screen, tape, run, wordsOf, journalVersions } = await pinned(process.argv[2]);
const load = name => JSON.parse(readFileSync(new URL(name, import.meta.url), "utf8"));
const saved = { ...load("results.json"), ...load("field.json").batches, paired: load("paired.json"),
                free: load("free.json") };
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


const comparison=(pair,h,k)=>SIDE[at(pair[0],h,k)[1]][at(pair[1],h,k)[1]];

// Compute the coefficient of a two-by-two determinant of differences.
// Only the latest and earlier reports of this star enter the sum.
function relay(history,sites) {
  const [a,b,c]=sites;
  let odd=0;
  for(let t=0;t<history.length;t++) {
    const x=history[t][0],y=history[history.length-1-t][1];
    odd^=(x[a]!==x[c]) & (y[b]!==y[c]);
    odd^=(x[b]!==x[c]) & (y[a]!==y[c]);
  }
  return odd?-1:1;
}

function play(level,key,bookings,record=saved[key+level]??saved[key],sameSeed=false) {
  const {n,across,back}=screen(false,level);
  const homes=Array.from({length:n},(_,i)=>i);
  const hash=sha();
  assert.equal(bookings.length,record.count);
  let sample;
  for (const [i,[opening,launch,reflector,dwell]] of bookings.entries()) {
    const history=[],running=[homes.map(()=>1),homes.map(()=>1)];
    let prior,initial,trigger;
    for(let r=0;r<=[5,11][level];r++) {
      const pair=[];
      for(let channel=0;channel<2;channel++) {
        const seed=record.first+(sameSeed?0:i)+100000*(2*r+channel);
        const options={level,seeds:[seed],full:true,named:"all",receipts:true};
        const inputs=tape(options,homes);
        const prepare={};
        for(const h of homes) {
          const {opening:start,requests,poles}=inputs[h];
          const near=Array.from(across.slice(3*h,3*h+3));
          const tail=r && at(prior[channel],h,2);
          const input=r?signed(tail[1],tail[3]):start;
          const entry={opening:input};
          const qs=Array.from(requests);
          if(r>=2 && channel===1) {
            for(let k=0;k<3;k++) {
              const first=at(pair[0],h,k)[1];
              const other=near.filter((_,s)=>s!==k);
              const bit=relay(history,[h,...other]);
              qs[k]=signed(qs[k],bit*SIDE[first][qs[k]]);
            }
            entry.requests=qs;
          }
          let pole=input;
          const x=Array.from(poles,(u,k)=>{
            const a=SIDE[pole][u], q=qs[k];
            pole=signed(q,a*SIDE[q][u]);
            return a;
          });
          if(r<2) {
            const desired=!r?(channel?parity(pair[0],h):opening?.[h]):launch?.[channel][h];
            if(desired && x[0]*x[1]*x[2]!==desired) entry.poles=[OPP[poles[0]],null,null];
          } else {
            const t=history.length-1;
            let sign=history[Math.max(0,t-1)][channel][h];
            for (let k=0;k<3;k++) {
              const j=near[k];
              const vector=initial[h]===initial[j]?history[t][channel]:running[channel];
              sign*=vector[h]*vector[j];
              if(t>0) sign*=comparison(prior,h,k)*comparison(prior,j,back[3*h+k]);
            }
            if(h===reflector) {
              if(dwell===undefined) {
                if(history.findIndex(w=>w[0][h]<0)===t) sign*=-1;
              } else {
                const seen=near.some(j=>history[t][0][j]<0 ||
                   (t>0 && [0,1,2].some(k=>comparison(prior,j,k)<0)));
                if(trigger===undefined && seen) trigger=t+dwell;
                if(trigger===t) sign*=-1;
              }
            }
            entry.poles=Array.from(poles,(u,k)=>signed(u,sign*x[(k+1)%3]));
          }
          prepare[h]=entry;
        }
        pair.push(check(run({...options,prepare}).files,seed,level));
      }
      for(const h of homes) for(const data of pair) hash.update(data.subarray(3*h,3*h+3));
      const fields=pair.map(data=>homes.map(h=>parity(data,h)));
      if(!r) {
        initial=fields[0];
        assert.deepEqual(initial,fields[1]);
        if(opening) assert.deepEqual(initial,opening);
      } else {
        if(r===1 && launch) assert.deepEqual(fields,launch);
        if(r>1) for(const h of homes) for(const c of [0,1]) running[c][h]*=history.at(-1)[c][h];
        history.push(fields);
      }
      prior=pair;
    }
    if(!i) sample=[initial,history[0][0].map((x,h)=>x*history[0][1][h])];
  }
  assert.equal(hash.digest("hex"),record.pages);
  console.log(key,level,bookings.length,"paired streams checked");
  return sample;
}

for(const level of [0,1]) {
  const {n,across}=screen(false,level);
  const plain=Array(n).fill(1);
  const impulse=i=>plain.map((_,j)=>i===j?-1:1);
  const [opening,difference]=play(level,"ordinary",Array.from({length:16},()=>[]));
  const launch=(i,d)=>[impulse(i),impulse(i).map((v,j)=>v*d[j])];
  play(level,"quiet",Array.from(across.slice(0,3),i=>[plain,launch(i,plain)]));
  play(level,"source",plain.map((_,i)=>[plain,launch(i,impulse(0))]));
  play(level,"mixed",plain.map((_,i)=>[opening,launch(i,difference)]));
}

const plain=Array(80).fill(1);
function timed(start,toggles,reflector) {
  const x=plain.map((_,i)=>i===start?-1:1);
  const y=x.map((v,i)=>((i%4===3)!==toggles.includes(i))?-v:v);
  return [plain,[x,y],reflector];
}
const far=[],bounce=[];
for(const flip of [[],[40,41,44,48,51,55,66,72,75]]) {
  for(const start of [0,35]) far.push(timed(start,flip));
}
for(const flip of [[],[9],[21],[9,21]]) {
  for(const start of [0,1]) bounce.push(timed(start,flip),timed(start,flip,1-start));
}
play(1,"one_way",far);
play(1,"return",[...bounce,...bounce]);
play(1,"clock",Array.from({length:8},()=>[plain]));

const waits=[],arrivals=[];
for(const flip of [[],[9,21]]) {
  for(const start of [0,1]) {
    const active=timed(start,flip,1-start);
    waits.push(timed(-1,flip),timed(start,flip),[...active,0],[...active,1]);
  }
}
play(1,"dwell",waits);
for(const mask of [0n,379571736700643752411232n,47315939091563469078624n,1771247771824257236992n]) {
  const toggles=plain.flatMap((_,i)=>((mask>>BigInt(i))&1n)?[i]:[]);
  for(const start of [0,29]) arrivals.push(timed(-1,toggles),timed(start,toggles));
}
play(1,"front",arrivals);
const echoes=[];
for(const [marks,pairs] of [
  [[20,22],[[3,21],[3,0],[23,21],[23,0]]],
  [[12,36],[[3,10],[3,1],[11,10],[11,1]]],
]) {
  for(const flip of [[],marks]) for(const [a,b] of pairs) for(const [i,j] of [[a,b],[b,a]]) {
    const active=timed(i,flip,j);
    echoes.push(timed(-1,flip),timed(i,flip),[...active,0],[...active,1]);
  }
}
play(1,"echo",echoes);

// Hidden launch field trials. The classifier only receives signed commands.
for(const [name,flips] of [["central",[]],["toggle",[3]]]) {
  play(1,name,plain.map((_,i)=>timed(i,flips)));
}

// Independent preparations for the two-channel reader.
const probes=[];
function pair(mask,reverse) {
  const a=plain.map((_,h)=>mask(h)?-1:1);
  const b=a.map((v,h)=>((h%4===3)!==(h===reverse))?-v:v);
  probes.push([plain,[a,b]]);
}
const patterns=[
  h=>h===0 || h===29, h=>h===3 || h===79, h=>h<3, h=>[9,21,50].includes(h),
  h=>h%2===0, h=>h<40, h=>h%5===0, h=>h.toString(2).split("1").length%2===0,
];
for(const change of [-1,3]) pair(()=>false,change);
for(const change of [-1,3]) for(const mask of patterns) {
  const swap=h=>mask(h)!==((h%4===3)!==(h===change));
  for(const f of [mask,swap]) {
    pair(f,change);
    pair(h=>!f(h),change);
  }
}
for(const mask of patterns.slice(0,4)) pair(mask,7);
play(1,"paired",probes);
play(1,"free",Array.from({length:24},()=>[]));

// Correlation experiment. The twins use the first calibration tape again.
const contrast=load("contrast.json");
for (const [arm,{calibration,test,twins}] of contrast.entries()) {
  const change=arm?166064215997666033664n:0n;
  const launch=a=>{
    const x=plain.map((_,i)=>((a>>BigInt(i))&1n)?-1:1);
    const y=x.map((v,i)=>((i%4===3 && i!==3)!==Boolean((change>>BigInt(i))&1n))?-v:v);
    return [plain,[x,y]];
  };
  const mixtures=(size,experiment)=>Array.from({length:size},(_,i)=>{
    const digest=sha().update("Crossing "+experiment+" "+i).digest("hex");
    let a=BigInt("0x"+digest.slice(-20));
    for (const [k,j] of [74n,76n].entries()) {
      if ((i>>k)&1) a|=1n<<j;
      else a&=~(1n<<j);
    }
    return launch(a);
  });
  play(1,"calibration",plain.map((_,i)=>launch(1n<<BigInt(i))),calibration);
  play(1,"mixtures",mixtures(32,"contrast"),test);
  if(!arm) play(1,"region",mixtures(64,"region"),load("region.json"));
  const matched=load("matched.json")[arm];
  play(1,"same draws",matched.launches.map(x=>launch(BigInt(x))),matched,true);
  for(const record of twins) play(1,"ambiguity",[launch(1n^BigInt(record.scores.flip))],record);
}
