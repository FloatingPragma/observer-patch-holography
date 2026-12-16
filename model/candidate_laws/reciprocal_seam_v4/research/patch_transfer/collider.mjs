// The Collider's v4 two-word gate acting on the single positive sector.
// When no active edge touches the occupied site the swap fixes the word.
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {comparisonGate} = await import(pathToFileURL(process.argv[2]).href);
const {edges} = JSON.parse(readFileSync(new URL('../../openwave/row_27/rail_match.json',import.meta.url)));
const {schedule} = JSON.parse(readFileSync(new URL('../../openwave/row_04/rail_tag.json',import.meta.url)));
const names='GABCDEHJKLF', n=names.length;
const energy=Array(n).fill(0);
for (const [i,j] of edges) energy[j]=energy[i]+1/108;
function layer(step,r,y) {
  const next=r.map((_,i)=>i);
  for (const edge of schedule[step%schedule.length]) {
    const [a,b]=Array.from(edge,site=>names.indexOf(site));
    next[a]=b;
    next[b]=a;
  }
  const u=[],v=[];
  comparisonGate(energy,next).forEach(({j,rr,ri,tr,ti},i)=>{
    u.push(rr*r[i]-ri*y[i]+tr*r[j]-ti*y[j]);
    v.push(rr*y[i]+ri*r[i]+tr*y[j]+ti*r[j]);
  });
  return [u,v];
}
const traces=[];
for (let launch=0; launch<n; launch++) {
  let r=Array(n).fill(0), y=Array(n).fill(0);
  r[launch]=1;
  const rows=[];
  for (let step=0; step<=30; step++) {
    rows.push(r.map((x,i)=>x*x+y[i]*y[i]));
    [r,y]=layer(step,r,y);
  }
  traces.push(rows);
}
process.stdout.write(JSON.stringify(traces));
