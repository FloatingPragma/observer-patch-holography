// Simulate both launches separately. Subtract only at the receiving end.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {SphereField} = await import(pathToFileURL(process.argv[2]));
const value = (v) => ({n:BigInt(v),d:1n});
for (const {p,t,w,m,frames} of JSON.parse(readFileSync(0))) {
  const {left,right,corners,e}=p;
  const field = v => new SphereField({left,right,corners,faces:corners.length})
      .load(e.map((x,i)=>value(i===t?v:x)));
  const a=field(0), b=field(w);
  for (const [n,d,E,B] of frames) {
    if(n){a.step();b.step();}
    for(const [key,expected] of [['E',E],['b',B]]) {
      const size=key==='E'?m:2;
      for(let i=0;i<a[key].length;i++){
        if(n && frames.length===2 && key==='b') continue;
        const change=b[key][i]*a.den-a[key][i]*b.den;
        assert.equal(change*BigInt(d),BigInt(expected[i]??0)*a.den*b.den);
        if(frames.length>2 && i>=size) assert.equal(change,0n);
      }
    }
  }
}
