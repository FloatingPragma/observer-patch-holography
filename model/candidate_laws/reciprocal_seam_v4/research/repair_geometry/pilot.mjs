// Optional distinct simultaneous-exposure comparison on the same three sites.
import assert from 'node:assert/strict';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {readFileSync} from 'node:fs';

const k=await import(pathToFileURL(resolve(process.argv[2],'science/reciprocal_seam_v4/kernel.mjs')));
assert.equal(k.variant,'continuous_repair');
const input=JSON.parse(readFileSync(new URL('boundary.json', import.meta.url)));
const sites=input.owners.slice(0,3);
const h=k.compile(k.sphere().peers,sites,[[0,1],[1,2]],{tags:[6,0,4],field:[0,0],marks:[0,0]});
const readings=[];
for(const t of [0,1,2,4,8,16]){
  const {p}=k.read(h,k.evolve(h,k.sharp(h),t));
  const opened=p.reduce((a,x,i)=>a+(h.words[i].marks[0]!==0?x:0),0);
  const other=p.reduce((a,x,i)=>a+(h.words[i].marks[1]!==0?x:0),0);
  const allSingles=p.reduce((a,x,i)=>a+(h.words[i].tags.every(b=>b>0&&b<6)?x:0),0);
  assert.ok(Math.abs(allSingles-opened-other)<1e-11);
  readings.push({exposure:t,mark25_66:opened,mark66_67:other,allSingles});
}
console.log(JSON.stringify({variant:k.variant,digest:k.digest,level1:input.manifest_sha256,sites,readings},null,2));
