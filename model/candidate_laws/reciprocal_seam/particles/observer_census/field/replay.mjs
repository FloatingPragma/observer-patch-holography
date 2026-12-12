// Read both ends through the Collider's public electric instrument.
import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const {collider,edges,faces,opening,tests,steps}=JSON.parse(readFileSync(0,'utf8'));
const path=resolve(collider,'docs/LSS/electric-field.js');
const sha256=createHash('sha256').update(readFileSync(path)).digest('hex');
assert.equal(sha256,'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField,rational}=await import(pathToFileURL(path));
function compare(a,b,scale) {
  assert.equal(a.n*b.d,-b.n*a.d);
  assert.equal((a.n*scale)%a.d,0n);
  return String(a.n*scale/a.d);
}
assert.throws(()=>compare(rational(1),rational(1),1n),assert.AssertionError);
const readings={};
for(const [name,offset] of Object.entries(tests)) {
  const initial=edges.map(([a,b],i)=>[a,b,rational(BigInt(opening[i])+BigInt(offset[i]))]);
  const field=new ElectricField(edges,faces,initial);
  const records=[];
  for(let k=0;k<=steps;k++) {
    const scale=9n**BigInt(k);
    records.push(edges.map(([a,b])=>compare(field.read(a,b),field.read(b,a),scale)));
    if(k<steps && name!=='frozen') field.step();
  }
  readings[name]=records;
}
process.stdout.write(JSON.stringify({sha256,readings}));
