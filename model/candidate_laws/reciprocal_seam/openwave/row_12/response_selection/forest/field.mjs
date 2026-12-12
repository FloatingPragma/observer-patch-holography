// Full-chart test of the boundary of the no-field theorem. The parent
// verifier pins the chart, Collider binary, readers and release inputs.
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {readFileSync, writeFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options:{archive:{type:'string'},ldc:{type:'string'},write:{type:'boolean'}}});
const parent = fileURLToPath(new URL('../native.mjs', import.meta.url));
const ldc = resolve(values.ldc ?? '../large-defect-collider');
const chart = JSON.parse(execFileSync(process.execPath,
  [parent,'--chart','--archive',values.archive,'--ldc',ldc]));
chart.faces = chart.corners.length;
const {edges,left,right,corners} = chart;
const base = join(ldc, 'docs/LSS');
const kernel = (await WebAssembly.instantiate(readFileSync(join(base,'engine/lss.wasm')))).instance.exports;
const {materialTerms,rational,showFraction} = await import(pathToFileURL(join(base,'electric-field.js')));
const {SphereField} = await import(pathToFileURL(join(base,'sphere-field.js')));

// A positive index means a stock arrives at the smaller-address owner.
// Each signed list is a directed path of dual edges between the two named
// faces. Its operated *owner* edges have no common endpoint, across all paths.
const general = {source:0, sink:11, paths:[
  [-2,36],[-4,-6,32],[-15,13,30],[29,38],[-45,47,-74,40],
  [-18,-56,88,102],[25,-51,100,-86,-65,-93]
]};
const single = {source:11, sink:13, paths:[
  [95],[-40],[93,-67],[-36,-3,-43,-74],[-102,89,82,-63]
]};
for (const {source,sink,paths} of [general,single]) {
  const owners = paths.flat().flatMap(t=>edges[Math.abs(t)]);
  assert.equal(new Set(owners).size,owners.length);
  for (const path of paths) {
    let f=source;
    for (const t of path) {
      const i=Math.abs(t);
      assert.equal(t>0?left[i]:right[i],f);
      f=t>0?right[i]:left[i];
    }
    assert.equal(f,sink);
  }
}

// Upper bound for each face from exact maximum matching on its incident
// nonbridge owner edges. Branch on using or omitting the first edge.
const adjacent = corners.map(()=>[]);
edges.forEach(([a,b],i)=>{
  if (left[i]===right[i]) return;
  adjacent[left[i]].push({next:right[i],i,a,b});
  adjacent[right[i]].push({next:left[i],i,a,b});
});
function free(edge,used) { return !used.has(edge.a) && !used.has(edge.b); }
function add(edge,used) { return new Set([...used,edge.a,edge.b]); }
function cap(list) {
  if (!list.length) return 0;
  const [head,...tail] = list, used=add(head,[]);
  return Math.max(cap(tail),1+cap(tail.filter(e=>free(e,used))));
}
const capacities=adjacent.map(cap);
assert.deepEqual(capacities.flatMap((n,f)=>n>=6?[f]:[]), [0,11]);
assert.equal(capacities[0],7);
assert.ok(!adjacent[0].some(e=>e.next===11));

// With one lower weak exchange the remaining signed colour flow splits
// into N simple dual paths and disposable cycles. Try paths in order of
// nondecreasing length. A matching has to hold across all paths.
function fits(s,t,n,budget,used,minLength=1) {
  if (!n) return true;
  const maxLength=Math.floor(budget/n);
  function visit(f,seen,occupied,len) {
    if (f===t) return len>=minLength && fits(s,t,n-1,budget-len,occupied,len);
    if (len===maxLength) return false;
    for (const edge of adjacent[f]) {
      if (seen.has(edge.next) || !free(edge,occupied)) continue;
      if (visit(edge.next,new Set([...seen,edge.next]),add(edge,occupied),len+1)) return true;
    }
    return false;
  }
  return visit(s,new Set([s]),used,0);
}
function possible(n,budget) {
  return edges.some((pair,i)=>{
    const s=left[i], t=right[i];
    return s!==t && Math.min(capacities[s],capacities[t])>=n+1 &&
      fits(s,t,n,budget-1,new Set(pair));
  });
}
const minima=[];
for (let n=1; n<=4; ++n) {
  const m=single.paths.slice(0,n+1).flat().length;
  assert.equal(possible(n,m),true);
  assert.equal(possible(n,m-1),false);
  minima.push(m);
}

function replay({source,sink,paths},p,q,num,den,wait) {
  // x = num/den in weak units. Use the released sign and amplitude.
  // Vary only the colour gain. A lower stock writes three negative raw units.
  const op=paths.slice(0,p+q).flatMap((path,j)=>path.map(t=>[t,j<p?5:1]));
  const stock=chart.owners.map(()=>0), field=new SphereField(chart);
  for (const [t,label] of op) stock[edges[Math.abs(t)][t>0?1:0]]=label;
  const start=stock.slice();
  function exchange([t,label]) {
    const i=Math.abs(t), [a,b]=edges[i];
    const terms=materialTerms(kernel,'exchange',stock[a],stock[b]);
    assert.equal(terms.length,1);
    const [term]=terms;
    assert.deepEqual([term.left,term.right,term.amplitudeHalves],[stock[b],stock[a],2]);
    assert.equal(term.changeThirds,Math.sign(t)*(label===5?-3:1));
    const delta=label===5?rational(term.changeThirds):rational(3*num*term.changeThirds,den);
    field.kickSeam(i,delta);
    [stock[a],stock[b]]=[term.left,term.right];
  }
  op.forEach(exchange);
  if (p===1 && paths===single.paths && num===p && den===q) {
    const norm=field.E.reduce((total,y)=>total+y*y,0n);
    assert.deepEqual(rational(norm,9n*field.den**2n),rational(q*q+op.length-1,q*q));
  }
  const gap=q*num-p*den;
  const sign=f=>Number(f===source)-Number(f===sink);
  for (let f=0; f<chart.faces; ++f)
    assert.deepEqual(field.circulation(f),rational(sign(f)*3*gap,den));
  if (wait) field.step();
  op.reverse().forEach(([t,label])=>exchange([-t,label]));
  assert.deepEqual(stock,start);
  for (let f=0; f<chart.faces; ++f)
    assert.deepEqual(field.flux(f),rational(wait?-sign(f)*gap:0,den));
  for (let i=0; i<edges.length; ++i) {
    // Independently calculate the drift from the face areas.
    const l=left[i], r=right[i];
    const top=sign(l)*corners[r]-sign(r)*corners[l];
    assert.deepEqual(field.seam(i),rational(wait?-2*gap*top:0,den*corners[l]*corners[r]));
  }
  assert.equal(field.equals(new SphereField(chart)),!wait || gap===0);
  return showFraction(field.flux(source));
}

function panel(family,p,q) {
  const chosen=family.paths.slice(0,p+q).flat();
  const matched=replay(family,p,q,p,q,true);
  const native=replay(family,p,q,1,3,true);
  const control=replay(family,p,q,p+q,q,true);
  const noStep=replay(family,p,q,p+q,q,false);
  return {ratio:showFraction(rational(p,q)),outward:chosen.length,matched,native,control,noStep};
}
const all=[], one=[];
for (let p=1;p<=6;++p) for (let q=1;p+q<=7;++q) {
  if (rational(p,q).d===BigInt(q)) all.push(panel(general,p,q));
  if (p===1 && q<=4) one.push(panel(single,p,q));
}
const minimumNorm2=minima.map((m,i)=>showFraction(rational((i+1)**2+m-1,(i+1)**2)));
const receipt={digests:chart.digests,capacities,minima,minimumNorm2,general,single,
  settings:[...new Set([...general.paths,...single.paths].flat().map(Math.abs))].sort((a,b)=>a-b)
    .map(i=>[i,...edges[i],left[i],right[i]]),
  all,one};
const file=new URL('field.json',import.meta.url);
if (values.write) writeFileSync(file, JSON.stringify(receipt,null,2)+'\n');
assert.deepEqual(receipt,JSON.parse(readFileSync(file)));
console.log(JSON.stringify({ratios:all.map(x=>x.ratio),oneLower:one}));
