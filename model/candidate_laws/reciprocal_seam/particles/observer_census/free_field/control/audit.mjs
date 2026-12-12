// Native calibration of mesh.cpp and measure.cpp against a complete chart.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { endianness, tmpdir } from 'node:os';
import { join, resolve } from 'node:path';
import { values, checked, manifest, native, full, rows, raw, peers, back, owners, g, census, chartFromWiring, SphereField, rational } from './control.mjs';

assert.equal(endianness(),'LE');
const electricPath = 'level3/material/electric.i8';
const electric_sha256 = manifest.files[electricPath].sha256;
const primary = await checked(electricPath,electric_sha256);
const tmp = mkdtempSync(join(tmpdir(),'rs-field-'));
const file = name => join(tmp,name);
const bytes = name => readFileSync(file(name));
const words = name => new Uint32Array(Uint8Array.from(bytes(name)).buffer);
const run = (name,...args) => JSON.parse(execFileSync(file(name),[tmp,tmp,...args.map(String)],
  {encoding:'utf8',stdio:['ignore','pipe','pipe']}));
const owner = d => Math.floor(d/3);
const reverse = d => 3*peers[d]+back[d];
const none = 0xffffffff;

function fixture(cuts) {
  const enrolled = full.enrolled.slice();
  for (const s of cuts) {
    const d = 3*full.seamA[s]+full.seamSlot[s];
    enrolled[d] = enrolled[reverse(d)] = 0;
  }
  return chartFromWiring({owners,peers,back,enrolled});
}

// A sphere patch by native gateway distance, independent of enrollment.
function mask(radius) {
  const seen = new Set([0]);
  for (let r=0; r<radius; r++) {
    for (const a of [...seen]) for (let s=0; s<3; s++) seen.add(peers[3*a+s]);
  }
  return Uint8Array.from({length:owners},(_,a) => +(radius===null || seen.has(a)));
}

function prepare(c,core) {
  const material = Buffer.from(rows), electric = Buffer.from(primary);
  if (c!==native) {
    // Synthetic guard, offer and electric bytes only for the C++ reader.
    // Use the single-face negative launch in thirds on each changed chart.
    electric.fill(0);
    const f = c.faceOfNative[3];
    c.enrolled.forEach((flag,d) => {
      const a = owner(d), s = d%3, offset = 48*a;
      material[offset+4+s] = flag ? 0 : 48;
      if (flag) material[offset+7] |= 1<<s;
      else material[offset+7] &= ~(1<<s);
      const t = c.seamOfDart[d];
      if (t>=0) electric[8*a+s] = 3*(a<peers[d] ? 1 : -1)*(+(c.left[t]===f)-+(c.right[t]===f));
    });
  }
  writeFileSync(file('core-mask.u8'),core);
  writeFileSync(file('rows.u8'),material);
  writeFileSync(file('electric.i8'),electric);
  const flux = d => electric.readInt8(8*owner(d)+d%3);
  const initial = new SphereField(c).load(Array.from(c.seamA,(a,s) => {
    const d = 3*a+c.seamSlot[s];
    assert.equal(flux(d)+flux(reverse(d)),0);
    return rational(flux(d));
  }));
  return initial;
}

const sweeps = new Map();
function test(label,c,radius=null) {
  const core = mask(radius);
  const initial = prepare(c,core);
  const mesh = run('mesh',owners,0);
  const F = mesh.closed_merged_faces;
  const measurements = run('measure',owners,F,mesh.arcs);
  const face = words('face'), corners = words('corners'), depth = words('depth');
  const curl = new Int32Array(words('curl').buffer);
  const panel = words('panel'), arcs = words('arcs'), start = words('start');
  const id = new Uint32Array(c.faces);
  const ldc = new Int32Array(F+1).fill(-1);
  for (let d=0; d<face.length; d++) {
    const k = face[d], f = c.faceOfNative[c.nativeOfDart[d]];
    if (!k) continue;
    assert.ok(core[owner(d)]);
    assert.ok((!id[f] || id[f]===k) && (ldc[k]===-1 || ldc[k]===f));
    id[f] = k; ldc[k] = f;
  }
  // Each certified face must agree at every dart, including suppressed ones.
  for (let d=0; d<face.length; d++) assert.equal(face[d],id[c.faceOfNative[c.nativeOfDart[d]]]);
  if (radius===null) assert.equal(c.faces,F);
  const distance = Array.from(id,x => x ? none : 0);
  for (let changed=true; changed;) {
    changed = false;
    c.left.forEach((l,s) => {
      const r = c.right[s];
      if (distance[l]>distance[r]+1) { distance[l]=distance[r]+1; changed=true; }
      if (distance[r]>distance[l]+1) { distance[r]=distance[l]+1; changed=true; }
    });
  }
  const contacts = new Set();
  let count = 0, changed = 0, onZero = 0;
  const listeners = [];
  const step = initial.clone().step();
  c.left.forEach((l,s) => {
    const r = c.right[s], d = 3*c.seamA[s]+c.seamSlot[s];
    if (l===r) return;
    if (id[l]) contacts.add(d);
    if (id[r]) contacts.add(reverse(d));
    if (!id[l] || !id[r]) return;
    count++;
    listeners.push([s,Math.min(distance[l],distance[r])]);
    if (step.E[s]*initial.den!==initial.E[s]*step.den) {
      changed++;
      if (initial.E[s]===0n) onZero++;
    }
  });
  assert.deepEqual([measurements.nonbridge_measured,measurements.first_changes,measurements.first_changes_on_zero],
    [count,changed,onZero]);
  let eligible = 0;
  for (let k=1; k<=F; k++) {
    const f = ldc[k];
    assert.equal(corners[k],c.corners[f]);
    assert.equal(depth[k],distance[f]);
    assert.deepEqual(rational(curl[k]),initial.circulation(f));
    if (distance[f]!==1 && start[k]!==start[k+1]) eligible++;
    for (let p=start[k]; p<start[k+1]; p++) {
      const d = arcs[2*p+1];
      assert.equal(face[d],k);
      assert.equal(arcs[2*p],face[reverse(d)]);
      assert.ok(contacts.delete(d));
    }
  }
  assert.equal(contacts.size,0);
  assert.equal(eligible,measurements.eligible_faces);
  // Independent dense support sweep on the complete Collider chart.
  if (!sweeps.has(c)) sweeps.set(c,census(c));
  const brute = sweeps.get(c);
  const shapes = brute.pairs.map(([a,b]) => {
    const degree = c.left.reduce((v,l,s) => v + +((l===a)!==(c.right[s]===a)),0);
    const contacts = c.left.reduce((v,l,s) => v + +((l===a && c.right[s]===b) || (l===b && c.right[s]===a)),0);
    const corners = [c.corners[a],c.corners[b]];
    return {corners,contacts,lambda:6*degree/corners[0]+6*contacts/corners[1]};
  });
  const expected = brute.pairs.filter(([a,b]) => distance[a]>1 && distance[b]>1)
    .map(([a,b]) => [id[a],id[b]].sort((x,y)=>x-y)).sort();
  const actual = bytes('pairs.tsv').toString().trim().split('\n').filter(Boolean)
    .map(line => line.trim().split(/\s+/).map(Number)).sort();
  assert.deepEqual(actual,expected);
  assert.equal(measurements.pairs,expected.length);

  // Each panel pointer follows an actual mature seam. Distinct roots per
  // interior connected component certify that the retained forest spans.
  const root = new Uint32Array(F+1);
  for (let k=1; k<=F; k++) {
    let v=k;
    for (let t=0; panel[v]; t++) {
      assert.ok(t<F);
      const d=panel[v]-1;
      assert.equal(face[reverse(d)],v);
      assert.ok(face[d] && face[d]!==v && c.seamOfDart[d]>=0);
      v=face[d];
    }
    root[k]=v;
  }
  for (const [s] of listeners) assert.equal(root[id[c.left[s]]],root[id[c.right[s]]]);
  const blocks = new Set(root.slice(1)).size;
  assert.equal(measurements.blocks,blocks);
  assert.equal(measurements.panel_rank,F-blocks);

  // With an opening magnetic difference confined to uncertified faces,
  // every promised reading must stay unchanged. Count first late failures.
  let later = 0;
  if (radius!==null) {
    const hidden = new SphereField(c).load([],Array.from(id,k => rational(k ? 0 : 1)));
    for (let n=1; n<=measurements.max_depth+1; n++) {
      hidden.step();
      for (const [s,d] of listeners) {
        if (n<=d) assert.equal(hidden.E[s],0n);
        if (n===d+1 && hidden.E[s]!==0n) later++;
      }
    }
    assert.ok(later>0);
  }
  return {label,radius,faces:F,eligible,all_pairs_checked:brute.examined,complete_pairs:brute.pairs,shapes,
    admitted_pairs:expected,certified_comparisons:count,changed,onZero,blocks,
    maximum_depth:measurements.max_depth,first_unpromised_changes:later};
}

try {
  for (const name of ['mesh','measure']) {
    execFileSync(process.env.CXX||'c++',['-O2','-std=c++17',resolve(import.meta.dirname,'../'+name+'.cpp'),'-o',file(name)]);
  }
  writeFileSync(file('neighbors.u32'),raw);
  writeFileSync(file('reverse.u8'),back);
  const cases = [test('registered',native),test('full',full),test('adjacent',g),
    test('nonadjacent',fixture([0,4,8,16,27,109,110,411,423])),
    test('unequal',fixture([1,6,10,14,21,26,27,411,423])),
    test('registered cropped',native,15),test('adjacent cropped',g,15),test('adjacent censored',g,6)];
  assert.deepEqual(cases.map(x=>x.admitted_pairs.length),[0,0,1,1,1,0,1,0]);
  assert.deepEqual(cases.slice(2,5).map(x=>x.shapes[0]),[
    {corners:[6,6],contacts:1,lambda:7},
    {corners:[6,6],contacts:0,lambda:6},
    {corners:[6,12],contacts:2,lambda:7},
  ]);
  const output = JSON.stringify({electric_sha256,cases},null,2)+'\n';
  const path = new URL('audit.json',import.meta.url);
  if (values.write) writeFileSync(path,output);
  else assert.equal(output,readFileSync(path,'utf8'));
  console.log('Verified mesh and measure on '+cases.length+' fixtures.');
} finally {
  rmSync(tmp,{recursive:true,force:true});
}
