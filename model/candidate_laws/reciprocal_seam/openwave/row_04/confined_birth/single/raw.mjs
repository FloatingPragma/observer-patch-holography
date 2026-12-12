import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
import assert from 'node:assert/strict';
const {SphereField}=await import(pathToFileURL(process.argv[2]));
const value=n=>({n:BigInt(n),d:1n});
const jobs=JSON.parse(readFileSync(0));
const runs=[];
for(const {p,j,m,words} of jobs) {
  const {left,right,corners,e}=p;
  const chart={left,right,corners,faces:corners.length};
  const trace=[];
  const other=left.findIndex((f,i)=>i>=m && f===2 && right[i]>=0);
  assert.ok(other>=m);
  for(const word of words) {
    const field=new SphereField(chart).load(e.map((x,i)=>value(word[i]??x)));
    const changed=field.clone().kickFace(2,value(7)).kickSeam(other,value(-13));
    const raw=[];
    for(let n=0;n<=16;n++){
      if(n){field.step();changed.step();}
      const {d,n:v}=field.seam(j);
      assert.equal(v*changed.den,changed.E[j]*d);
      if(n===1)assert.notEqual(field.E[other]*changed.den,changed.E[other]*field.den);
      raw.push(String(v)+'/'+String(d));
    }
    trace.push(raw);
  }
  runs.push(trace);
}
process.stdout.write(JSON.stringify(runs));
