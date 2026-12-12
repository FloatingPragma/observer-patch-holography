// Run one unchanged field step. No sender outcome or private bit in the output.
import {readFileSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {pathToFileURL} from 'node:url';
const {SphereField} = await import(pathToFileURL(process.argv[2]));
const patches = JSON.parse(gunzipSync(readFileSync(process.argv[3])));
const trials = patches.map(({left, right, corners, e, taps}) => {
  const field = new SphereField({left, right, corners, faces: corners.length})
    .load(e.map(v => ({n:BigInt(v), d:1n})));
  field.step({n:1n, d:3n});
  const read = {};
  for(const [i,t] of taps.entries()){
    if(t[6] || t[7] || right[i]<0) continue;
    if(e[i] || right[i]<0) throw Error('invalid witness');
    read[i]=String(field.E[i])+'/'+String(field.den);
  }
  if(process.argv[4]!=='later') return read;
  const peer={},later={},inner = new Set([0,1]);
  for(const [i,l] of left.entries()) {
    if(l<2) inner.add(right[i]);
    if(right[i]>=0 && (!taps[i][6] || !taps[i][7])) peer[i]=String(field.E[i])+'/'+String(field.den);
  }
  const old=field.E.slice(), den=field.den;
  field.step({n:1n, d:3n});
  for(const k of Object.keys(read)) if(inner.has(left[k]) && inner.has(right[k])){
    later[k]=String(field.E[k]*den-old[k]*field.den)+'/'+String(field.den*den);
  }
  return {peer,later};
});
process.stdout.write(JSON.stringify(trials));
