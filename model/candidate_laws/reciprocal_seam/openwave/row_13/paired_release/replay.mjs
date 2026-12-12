// Cross-check native service amplitudes, field histories and charge comparisons with the LDC kernel.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {join,resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options:{archive:{type:'string'},ldc:{type:'string'},write:{type:'boolean'}}});
assert.ok(values.archive,'Supply the release observations directory.');
const local = p=>new URL(p,import.meta.url);
const sha = b=>createHash('sha256').update(b).digest('hex');
const source = readFileSync(local('readings.json'));
const data = JSON.parse(source);
const pins = JSON.parse(readFileSync(local('../../row_12/closed_components/native-columns.json')));
const root = resolve(values.ldc??fileURLToPath(local('../../../../../../../large-defect-collider')));
const engine = join(root,'docs/LSS');
const wasm = readFileSync(join(engine,'engine/lss.wasm'));
const reader = join(engine,'electric-field.js'), full = join(engine,'sphere-field.js');
assert.equal(sha(wasm),pins.wasm_sha256);
assert.equal(sha(readFileSync(reader)),pins.reader_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {materialTerms,rational,showFraction} = await import(pathToFileURL(reader));
const {chartFromWiring,SphereField} = await import(pathToFileURL(full));
const input = join(values.archive,'level1');
const manifestBytes = readFileSync(join(input,'manifest.json'));
const manifest = JSON.parse(manifestBytes);
assert.equal(sha(manifestBytes),data.level1_manifest_sha256);
function archive(name) {
  const bytes = readFileSync(join(input,'material',name));
  assert.equal(sha(bytes),manifest.files['level1/material/'+name].sha256);
  return bytes;
}
const back=archive('reverse.u8'), rows=archive('rows.u8'), nb=archive('neighbors.u32');
const peers=Array.from(back,(_,i)=>nb.readUInt32LE(4*i));
const enrolled=Array.from(back,(t,i)=>Number(Boolean(
  (rows[48*Math.floor(i/3)+7]&(1<<(i%3))) && (rows[48*peers[i]+7]&(1<<t)))));
const chart = chartFromWiring({owners:manifest.owners,peers,back,enrolled});
const edges = Array.from(chart.seamA,(a,i)=>[a,chart.seamB[i]]);
const graph = Array.from(chart.owners,()=>[]);
const edge = new Map();
for (const [i,[a,b]] of edges.entries()) {
  graph[a].push(b); graph[b].push(a);
  edge.set(a+','+b,i); edge.set(b+','+a,i);
}
assert.deepEqual([graph.length,edges.length,chart.faces],[80,105,27]);
const adjacent = (a,b)=>edge.get(a+','+b);
const parse = q=>rational(...q.split('/'));
const sub = (x,y)=>rational(x.n*y.d-y.n*x.d,x.d*y.d);
const units = ({n,d})=>showFraction(rational(n,18n*d));
const norm = f=>units(f.form());
const q = [0,1,1,1,0,-3,-3];
const terms = (x,a,b)=>materialTerms(kernel,x,a,b);
const isSingle = i=>1<=i&&i<=5;
let identity = 0, fixedSingle = 0;
for(let a=0;a<7;a++) for(let b=0;b<7;b++) {
  const changes = terms('repair',a,b);
  if(changes.length===1) {
    const t = changes[0];
    assert.deepEqual([t.left,t.right,t.changeThirds,t.amplitudeHalves,t.collar],[a,b,0,2,null]);
    identity++;
    if(isSingle(a)||isSingle(b)) fixedSingle++;
  } else {
    assert.deepEqual([a,b].sort(),[0,6]);
    assert.equal(changes.length,4);
    assert.equal(new Set(changes.map(x=>x.coin+','+x.left)).size,4);
    for(const t of changes) {
      assert.deepEqual([t.left,t.right].sort(),[4,5]);
      assert.equal(t.amplitudeHalves,t.left===4?1:-1);
      assert.equal(t.changeThirds,q[t.left]-q[a]);
    }
  }
  const [s] = terms('exchange',a,b);
  assert.deepEqual([s.left,s.right,s.changeThirds,s.amplitudeHalves],[b,a,q[b]-q[a],2]);
}
assert.deepEqual([identity,fixedSingle],[47,45]);
const base = recipe=>{
  const p=recipe.potential.map(parse);
  return new SphereField(chart).load(edges.map(([a,b])=>sub(p[a],p[b])));
};
function apply(f,stock,a,b,t) {
  assert.equal(t.changeThirds,q[t.left]-q[stock[a]]);
  assert.equal(t.changeThirds,q[stock[b]]-q[t.right]);
  f.kickSeam(adjacent(a,b),rational((a<b?1:-1)*t.changeThirds));
  stock[a]=t.left; stock[b]=t.right;
}
function path(start,end) {
  const queue=[[start]], seen=new Set([start]);
  for(const route of queue) {
    const i=route.at(-1);
    if(i===end) return route;
    for(const j of graph[i]) if(!seen.has(j)) {
      seen.add(j); queue.push([...route,j]);
    }
  }
  throw new Error('Unreachable endpoint');
}
function transfer(f,status,route) {
  const tour=route.slice(1).map((b,i)=>[route[i],b]);
  for(const [a,b] of [...tour,...tour.slice(0,-1).reverse()]) {
    apply(f,status,a,b,terms('exchange',status[a],status[b])[0]);
  }
}
function check(f,status,recipe) {
  const actual=f.gauss();
  assert.deepEqual(actual,status.map(v=>rational(q[v])));
  for(const [a,b] of edges) {
    const x=f.read(a,b), y=f.read(b,a);
    assert.equal(x.n,-y.n);
    assert.equal(x.d,y.d);
  }
  return recipe.centres.map((c,j)=>{
    const region=new Set([c,...recipe.pairs[j]]);
    let total=0n;
    for(const a of region) for(const b of graph[a]) if(!region.has(b)) {
      total+=(a<b?1n:-1n)*f.E[adjacent(a,b)];
    }
    assert.equal(total%f.den,0n);
    return Number(total/f.den);
  });
}
// Exact inputs and conclusion of PairedRelease.full_field on a complete chart.
function verifyBound(f,status) {
  const d=f.den, square=x=>x*x;
  const lower=status.map(i=>Number(q[i]===-3));
  const k=BigInt(lower.filter(Boolean).length);
  const residual=status.map(i=>BigInt(q[i]));
  const divergence=Array.from(status,()=>0n);
  let size=0n,dot=0n,curl=0n,norm=0n,slot=0n;
  for (const [i,[a,b]] of edges.entries()) {
    const cut=BigInt(lower[b]-lower[a]);
    const u=f.b[chart.left[i]]-f.b[chart.right[i]];
    const x=6n*(f.E[i]-cut*d)-u;
    residual[a]-=cut; residual[b]+=cut;
    divergence[a]+=x; divergence[b]-=x;
    size+=square(cut); dot+=cut*f.E[i]; curl+=cut*u;
    norm+=square(u); slot+=square(x);
  }
  assert.equal(dot,3n*k*d);
  assert.equal(curl,0n);
  assert.ok(size<=3n*k);
  let mismatch=0n, corners=0n, area=0n;
  for (let a=0;a<graph.length;a++) {
    assert.equal(divergence[a],6n*d*residual[a]);
    mismatch+=square(residual[a]);
    let y=0n;
    for (let r=0;r<3;r++) {
      const face=chart.faceOfNative[chart.nativeOfDart[3*a+r]];
      y+=f.b[face];
      area+=square(f.b[face]);
    }
    corners+=square(y);
  }
  assert.equal(3n*area-2n*norm,corners);
  assert.ok(slot>=6n*mismatch*d*d);
  const conserved=f.form();
  assert.equal(72n*conserved.n*d*d,
    conserved.d*((216n*k+72n*(3n*k-size))*d*d +2n*slot+9n*area+corners));
}
function wait(f,status,recipe) {
  verifyBound(f,status);
  const start=f.clone(), cuts=check(f,status,recipe), initial=norm(f);
  for(const [a,b] of edges) assert.equal(terms('repair',status[a],status[b]).length,1);
  for(let j=1;j<=8;j++) {
    f.step();
    assert.equal(norm(f),initial);
    assert.deepEqual(check(f,status,recipe),cuts);
  }
  const result={cuts,changed_links_after_eight:edges.filter((_,i)=>
    f.E[i]*start.den!==start.E[i]*f.den).length,
    nonzero_faces_after_eight:f.b.filter(x=>x!==0n).length};
  verifyBound(f,status);
  const inverse=f.clone();
  for(let j=0;j<8;j++) inverse.step(rational(1,3),true);
  assert.ok(inverse.equals(start));
  return result;
}
function displacement(f,status,recipe,record) {
  const initial=f.form();
  const [a,b]=record.booked.seam;
  apply(f,status,a,b,terms('exchange',status[a],status[b])[0]);
  assert.equal(units(sub(f.form(),initial)),record.booked.least_change);
  return wait(f,status,recipe);
}
function activeControl(f,status,recipe) {
  // On the control copy replace a background lower by an equally charged double,
  // and exchange a single nearby background tip with an empty remote address.
  const shell=new Set([...recipe.centres,...recipe.thirds,...recipe.pairs.flat()]);
  const a=status.findIndex((v,i)=>v===5&&!shell.has(i)&&graph[i].every(j=>q[status[j]]===1));
  assert.ok(a>=0);
  const b=graph[a][0], blank=status.indexOf(0);
  assert.ok(blank>=0&&!shell.has(b));
  status[a]=6;
  transfer(f,status,path(b,blank));
  const initial=check(f,status,recipe);
  const outcomes=[];
  for(const t of terms('repair',6,0).filter(t=>t.coin===0)) {
    const state=status.slice(), arm=f.clone();
    apply(arm,state,a,b,t);
    const result=wait(arm,state,recipe);
    assert.deepEqual(result.cuts,initial);
    outcomes.push({current:t.changeThirds,...result});
  }
  return {external_service:[a,b],vacancy:blank,outcomes};
}
const cases={};
for(const [name,entry] of Object.entries(data.cases)) {
  const recipe=entry.writes, result={};
  cases[name]=result;
  if(entry.original) {
    const old=entry.original, status=old.initial_stocks, f=base(old);
    assert.equal(norm(f),old.field.minimum);
    const idle=wait(f.clone(),status,recipe);
    assert.equal(idle.changed_links_after_eight,0);
    const pulse=f.clone();
    pulse.kickFace(0);
    const kicked=wait(pulse,status,recipe);
    assert.ok(kicked.changed_links_after_eight>0);
    const displaced=displacement(f.clone(),status.slice(),recipe,old);
    result.original={idle,kicked,displaced};
  }
  const initial=base(recipe);
  const prepared=recipe.initial_stocks;
  assert.deepEqual(check(initial,prepared,recipe),[2,2,2]);
  for(const branch of ['withhold','repair']) {
    const t=branch==='withhold'?terms(branch,0,6):terms(branch,4,6);
    assert.equal(t.length,1);
    assert.equal(t[0].changeThirds,0);
  }
  const signs=new Set();
  for(let k=0;k<64;k++) {
    const status=prepared.slice(), f=initial.clone();
    let coins='', label='', sign=1;
    for(let j=0;j<3;j++) {
      const a=recipe.centres[j], b=recipe.thirds[j];
      const t=terms('repair',status[a],status[b])[(k>>(2*j))&3];
      apply(f,status,a,b,t);
      coins+=t.coin; label+=t.left===4?'U':'D'; sign*=t.amplitudeHalves;
    }
    signs.add(label+'/'+coins);
    assert.equal(sign,(-1)**[...label].filter(v=>v==='D').length);
    const ref=recipe.arms[label];
    assert.equal(norm(f),ref.field.released);
    assert.deepEqual(check(f,status,recipe),ref.cuts);
    if(coins!=='000') continue;
    const free=wait(f.clone(),status,recipe);
    const moved=displacement(f.clone(),status.slice(),recipe,ref);
    result[label]={free,moved};
    if(['UDD','DUU'].includes(label)) {
      result[label].active_external=activeControl(f.clone(),status.slice(),recipe);
    }
  }
  assert.equal(signs.size,64);
}
const report={input_sha256:sha(source),level1_manifest_sha256:sha(manifestBytes),
  wasm_sha256:sha(wasm),electric_reader_sha256:sha(readFileSync(reader)),
  sphere_field_sha256:sha(readFileSync(full)),owners:graph.length,seams:edges.length,faces:chart.faces,
  identity_primary_columns:identity,primary_columns_touching_a_single:fixedSingle,
  owner_record_counts_after_release:8,distinct_collar_histories_per_geometry:64,cases};
const dest=local('replay.json');
if(values.write) writeFileSync(dest,JSON.stringify(report,null,2)+'\n');
else assert.deepEqual(report,JSON.parse(readFileSync(dest)));
console.log('Checked',Object.keys(cases).length,'geometries and all collar histories.');
