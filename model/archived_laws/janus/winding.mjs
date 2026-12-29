// Compare the Collider's independent crossing and zero counters with OPH.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const root = process.argv[2];
assert(root, "Pass the pinned Collider docs/kernel directory");
const file = name => pathToFileURL(resolve(root, name));
const sha = data => createHash("sha256").update(data).digest("hex");
for (const [name, hash] of Object.entries({
  "janus-readers.js": "81e16215cecc3a277a3ae0f6bc2172cf31c5898311f57ce2012ac1a81a9c7daa",
  "janus.js": "c704656c971ab0d8644de8c73f561490156d547dad3c127a3d780d65a488d690",
  "janus-tables.js": "7504a9cccfa87ec1d8b12d1415e15e4edd4d8c2ddbed47b585fab2fc1fcd00db",
  "sha256.js": "ef4767078c3ed843526094d4fc6799e400c84baeeee7c618ce22ce87ad2e5654",
})) {
  assert.equal(sha(readFileSync(file(name), "utf8").replaceAll("\r\n","\n")), hash);
}
const { pair, cores, readings, ValueError, law } = await import(file("janus-readers.js"));
const degree = points => pair.edges(points).reduce((n,[p,q]) => n + pair.crossing(p,q), 0);

function audit(run) {
  const links = readings.decode(run.seals);
  const loops = [];
  for (const [i,row] of links.entries()) for (const j of row) {
    if (loops.some(loop => pair.edges(loop).some(([a,b]) => a===i && b===j))) continue;
    const loop = [i,j];
    while (true) {
      const around = links[loop.at(-1)];
      const h = around[(around.indexOf(loop.at(-2))+1)%3];
      if (h===i) break;
      assert(!loop.includes(h));
      loop.push(h);
    }
    loops.push(loop);
  }
  loops.sort((a,b) => a[0]-b[0] || a[1]-b[1]);
  const all = [];
  for(let v=4; v<run.clocks[0].length; v++) for (const loop of loops) {
    const p = loop.map(i=>pair.held(run,i,v));
    const q = loop.map(i=>pair.held(run,i,v+1));
    try {
      const flow = p.map((a,i)=>{
        const j = (i+1)%p.length;
        return degree([a,p[j],q[j],q[i]]);
      });
      all.push([v,loop,degree(p),degree(q),flow]);
    } catch (e) {
      if (!(e instanceof ValueError) || !e.message.includes("Unresolved arc")) throw e;
      all.push([v,loop,null]);
    }
  }
  return [run.digest,sha(JSON.stringify(all))];
}

const base = pair.certificate();
const first = base.original;
const lines = [first.run,base.opposite_pole_author_2_slot_3.run,
  ...[20261224,14253500].map(seed=>law.run(1,law.opening(80,seed)))].map(audit);
const peak = [516,517,518].map(t=>cores.possible_counts(pair.LOOPS[1].map(h=>{
  const a=first.rows.get(6).get(h), b=first.rows.get(7).get(h);
  return a.map((v,i)=>v.map((x,j)=>x*(1000-t)+t*b[i][j]));
})));
const asynchronous = pair.LOOPS.map(loop => Array.from({length:32},(_,mask) =>
  cores.possible_counts(loop.map((h,i) => first.rows.get(6+((mask>>i)&1)).get(h))))
  .flatMap((options,i) => options.length>1 ? [i] : []));
const record = JSON.parse(readFileSync(new URL("./winding.json", import.meta.url), "utf8"));
assert.deepEqual(lines,record.cases.map(c=>[c.digest,c.sha256]));
assert.deepEqual(asynchronous,record.interval.asynchronous);
const distinct = items=>[...new Set(items.map(x=>JSON.stringify(x)))].sort();
assert.deepEqual(peak.map(distinct),record.interval.peak.map(distinct));
console.log("All four journals, all contact tables, three fractions and 64 selections agree.");

// Recover the six observers' input to the interval test. Only delivered
// pages enter the sums. The opening file is checked for provenance.
const receipt = JSON.parse(readFileSync(new URL("./records/loop420.json", import.meta.url), "utf8"));
const {run,pageOf,wordsOf,journalVersions} = await import(file("janus.js"));
const {files} = run({mode:"sphere",level:3,seeds:["321"],named:"all",full:true,receipts:true});
for (const [name,hash] of Object.entries(receipt.files)) {
  assert.equal(sha(files.get(name)),hash);
}
const words = wordsOf(files.get("journals-all.u32"));
const pages = files.get("pages-321.bin");
const rows = {};
let offset = 0;
for (let i=0; i<1280; i++) {
  const [h,n] = words.subarray(offset,offset+2);
  assert.equal(h,i);
  if (receipt.loop.includes(h)) {
    const seen = new Set();
    const a = new Array(12).fill(0), b = new Array(12).fill(0);
    for (const {version,runs} of journalVersions(words.subarray(offset+2,offset+2+n))) {
      if (version>11) break;
      for (let j=0; j<runs.length; j+=2) {
        for (let k=runs[j]; k<runs[j+1]; k++) {
          assert(!seen.has(k));
          seen.add(k);
          for (let l=0; l<3; l++) {
            const [x,q,y,w] = pageOf(pages[3*k+l]);
            assert.equal(x*y,w);
            a[q]+=x;
            b[q]+=y;
          }
        }
      }
      if (version>=6) (rows[version]??={})[i]=[a.slice(),b.slice()];
    }
  }
  offset+=2+n;
}
assert.equal(offset,words.length);
assert.deepEqual(rows,receipt.commands);
console.log("Level 3 full opening, replies, journals and 36 command pairs agree.");
