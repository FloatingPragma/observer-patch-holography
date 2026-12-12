// Rebuild the chart in the Collider and send the unit difference between
// the two local choices. Round each signed reading down to a finite grid.
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {sphereChart, SphereField} = await import(pathToFileURL(process.argv[2]));
const {jobs,width,times} = JSON.parse(readFileSync(0, 'utf8'));
const chart = sphereChart({level:1,seed:2026120113});
const edges = Array.from(chart.seamA, (a,i) => [a,chart.seamB[i]]);
const orient = path => path.slice(1).map((v,i) => {
  const u = path[i];
  const k = edges.findIndex(([a,b]) => a===Math.min(u,v) && b===Math.max(u,v));
  if (k<0) throw Error('missing seam');
  return [k,u<v ? 1n : -1n];
});
const scale = 1000000000000n;
const floor = (x,d) => x>=0n ? x/d : -((-x+d-1n)/d);
let weights = [1n];
for (let j=0;j<times;j++) {
  const next = Array(weights.length + width - 1).fill(0n);
  for (const [i,w] of weights.entries()) {
    for (let k=0;k<width;k++) next[i+k] += w;
  }
  weights = next;
}
const reads = jobs.map(({send,listen}) => {
  const f = new SphereField(chart);
  const path = orient(listen);
  for (const [i,v] of orient(send)) f.kickSeam(i,{n:v,d:1n});
  let z=0n;
  const opening=[];
  for (const [t,w] of weights.entries()) {
    const sum = path.reduce((s,[i,v]) => s + v*f.E[i], 0n);
    if (t<4) opening.push(Number(floor(sum*scale,f.den)));
    z += w*floor(sum*scale,f.den);
    if (t+1<weights.length) f.step();
  }
  return {opening,weighted:Number(floor(z, BigInt(width)**BigInt(times)))};
});
process.stdout.write(JSON.stringify({edges,reads}));
