/** Receiver calibration for a freely evolving compact field difference.
 *  Run with Node 22+ in a checkout beside large-defect-collider. See README.
 */
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { parseArgs } from 'node:util';

const release = '20261203-electric-seams-v1';
const online = 'https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/' + release + '/observations';
const { values } = parseArgs({options: {
  collider: {type:'string', default:resolve(import.meta.dirname,'../../../../../../../../large-defect-collider')},
  archive: {type:'string'}, online: {type:'boolean'}, write: {type:'boolean'},
}});
assert.ok(!(values.archive && values.online), 'Choose --archive DIR or --online');
const archive = values.archive ?? '/Volumes/My Passport/OPH Universes/Reciprocal Seam/' + release + '/observations';
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
async function checked(name, digest) {
  let raw;
  if (values.online) {
    const response = await fetch(online + '/' + name);
    assert.ok(response.ok, name + ' HTTP ' + response.status);
    raw = Buffer.from(await response.arrayBuffer());
  } else raw = readFileSync(resolve(archive, name));
  assert.equal(sha(raw), digest, name);
  return raw;
}

const manifest_sha256 = '3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135';
const manifest = JSON.parse(await checked('level3/manifest.json', manifest_sha256));
const { owners, run, seed } = manifest;
assert.deepEqual([manifest.release,run,owners,seed], [release,'level3',1280,2026120113]);
const material_sha256 = {};
const [raw,back,ports,rows] = await Promise.all(['neighbors.u32','reverse.u8','ports.u8','rows.u8'].map(name => {
  const path = 'level3/material/' + name;
  return checked(path, material_sha256[name] = manifest.files[path].sha256);
}));
const peers = Int32Array.from({length:3*owners}, (_,i) => raw.readUInt32LE(4*i));

const ldc_sha256 = {
  'sphere-field.js':'f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e',
  'electric-field.js':'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6',
  'native-settlement.js':'7bd692b9b90cf0adfe6db1a13e312921e8e8742a1aa9a33de92792a05780b56c',
};
const moduleURL = name => pathToFileURL(resolve(values.collider,'docs/LSS',name));
for (const [name,digest] of Object.entries(ldc_sha256)) assert.equal(sha(readFileSync(moduleURL(name))),digest,name);
const { sphereChart, chartFromWiring, chartDigest, SphereField } = await import(moduleURL('sphere-field.js'));
const { rational, showFraction } = await import(moduleURL('electric-field.js'));
const native = sphereChart({level:3,seed});
assert.deepEqual(native.peers,peers);
assert.ok(native.back.every((r,d) => back[d] === r));
assert.ok(native.enrolled.every((flag,d) => flag === +(rows[48*Math.floor(d/3)+4+d%3]>>4 !== 3)));

// Commission a distinct, known-positive enrollment on exactly this wiring.
function gateway(g,s) {
  const a = g.seamA[s], b = g.seamB[s], slot_a = g.seamSlot[s], slot_b = back[3*a+slot_a];
  assert.equal(peers[3*b+slot_b],a);
  assert.equal(g.seamOfDart[3*b+slot_b],s);
  return {seam:s, a, slot_a, port_a:ports[3*a+slot_a], b, slot_b, port_b:ports[3*b+slot_b]};
}
const full = sphereChart({level:3,full:true});
const cuts = [1,6,16,21,28,411,423].map(s => gateway(full,s));
const enrolled = new Uint8Array(3*owners).fill(1);
for (const {a,slot_a,b,slot_b} of cuts) enrolled[3*a+slot_a] = enrolled[3*b+slot_b] = 0;
const g = chartFromWiring({owners,peers,back,enrolled,observer:0});
const chart = chartDigest(g);
assert.equal(chart.V,owners);
const pair_native = [3,4], pair = pair_native.map(f => g.faceOfNative[f]);
const [i,j] = pair;
assert.deepEqual(pair.map(f => g.corners[f]),[6,6]);
const signed = (left,right) => +(left===i) - +(right===i) - +(left===j) + +(right===j);
const template = Array.from(g.left,(l,s) => signed(l,g.right[s]));
const shared = gateway(g,template.indexOf(2));
const side = gateway(g,template.indexOf(-1));
const exterior = g.right[side.seam];
assert.equal(g.corners[exterior],48);
assert.equal(template.filter(x => x!==0).length,11);

// Exhaust every support on the small complete charts without adjacency
// filters. For u=(corners[b],-corners[a]), A u has opposite equal entries.
// Form C^T C u by adding the two directed readings of every incident seam.
function census(c) {
  const incident = Array.from(c.corners,() => []);
  c.left.forEach((a,s) => {
    const b = c.right[s];
    if (a!==b) { incident[a].push(b); incident[b].push(a); }
  });
  const turns = new Int32Array(c.faces);
  const pairs = [];
  let examined = 0;
  for (let a=0; a<c.faces; a++) for (let b=a+1; b<c.faces; b++) {
    examined++;
    turns.fill(0);
    for (const f of incident[a]) { turns[a] += c.corners[b]; turns[f] -= c.corners[b]; }
    for (const f of incident[b]) { turns[b] -= c.corners[a]; turns[f] += c.corners[a]; }
    if (turns[a]<=0 || turns[a]!==-turns[b]) continue;
    if (turns.every((v,f) => v===0 || f===a || f===b)) pairs.push([a,b]);
  }
  return {examined,pairs};
}
const seeded_census = census(native), commissioned_census = census(g);
assert.deepEqual(seeded_census.pairs,[]);
assert.deepEqual(commissioned_census.pairs,[pair]);

const launch = (chart,first,second) => new SphereField(chart).load(Array.from(chart.left, (l,s) => {
  const v = f => +(f===first) - +(f===second);
  return rational(v(l)-v(chart.right[s]));
}));
const pure = launch(g,i,j);
const start = pure.clone();
// Add a magnetic disturbance outside the pair with zero net flux.
const return_face = g.corners.findIndex((k,f) => k===6 && f!==i && f!==j);
const perturbed = pure.clone().kickFace(exterior).kickFace(return_face,rational(-8));
const blank = new SphereField(g);
const read = (field,{a,b}) => field.read(a,b);
function projection(field) {
  // Direct sum of the two signed receiver loops, divided by ||Cu||².
  const a = field.circulation(i), b = field.circulation(j);
  return rational(a.n*b.d-b.n*a.d,14n*a.d*b.d);
}
const trace = [];
let previous = rational(0), expected = rational(1);
for (let n=0; n<=8; n++) {
  // Every receiver and its peer. Include the bridge and quiet seams.
  for (let s=0; s<template.length; s++) {
    const a = g.seamA[s], b = g.seamB[s], predicted = BigInt(template[s])*expected.n;
    assert.deepEqual(pure.read(a,b),rational(predicted,expected.d));
    assert.deepEqual(pure.read(b,a),rational(-predicted,expected.d));
    assert.deepEqual(blank.read(a,b),rational(0));
  }
  for (const field of [pure,perturbed]) {
    assert.equal(field.totalFlux().n,0n);
    assert.ok(field.gauss().every(x => x.n===0n));
  }
  assert.deepEqual(pure.form(),rational(14));
  assert.ok(pure.b.every((x,f) => x===0n || f===i || f===j));
  assert.deepEqual(projection(pure),expected);
  assert.deepEqual(projection(perturbed),expected);
  if (n===1) assert.notDeepEqual(read(perturbed,side),read(pure,side));
  trace.push({n, shared:showFraction(read(pure,shared)), side:showFraction(read(pure,side)),
    with_exterior_kick_side:showFraction(read(perturbed,side)), projection:showFraction(projection(pure)),
    with_exterior_kick_projection:showFraction(projection(perturbed))});
  if (n===8) break;
  [previous,expected] = [expected, n===0 ? rational(2,9) :
    rational(11n*expected.n*previous.d-9n*previous.n*expected.d,9n*expected.d*previous.d)];
  pure.step(); perturbed.step(); blank.step();
}
for (let n=0; n<8; n++) pure.step(rational(1,3),true);
assert.ok(pure.equals(start));

function firstLeak(field,[a,b]) {
  const c = field.chart;
  const outside = Array.from(c.left, (l,s) => [l,c.right[s]].every(f => f!==a && f!==b));
  const quiet = outside.findIndex((ok,s) => ok && field.seam(s).n!==0n);
  assert.equal(quiet,-1);
  field.step();
  const s = outside.findIndex((ok,s) => ok && field.seam(s).n!==0n);
  assert.ok(s>=0,'Control must change an initially quiet outside receiver');
  const listener = gateway(c,s);
  return {listener, opening:'0', after_one:showFraction(read(field,listener))};
}
const one_face = firstLeak(launch(g,i),pair);
const no_cuts = firstLeak(launch(full,...pair_native),pair_native);
const result = {release,run,seed,manifest_sha256,material_sha256,ldc_sha256,
  seeded_chart:chartDigest(native), cuts, chart, pair_native, pair, exterior, return_face, shared, side,
  seeded_census, commissioned_census, trace, one_face, no_cuts};
const path = new URL('readings.json',import.meta.url);
const output = JSON.stringify(result,null,2)+'\n';
if (values.write) writeFileSync(path,output);
else assert.equal(output,readFileSync(path,'utf8'));
console.log((values.write ? 'Saved' : 'Verified')+' Level 3 controls and ' + (2*chart.E*trace.length) + ' directed readings.');

// The integration audit runs these same checks before exercising mesh/measure.
export { values, checked, manifest, native, full, rows, raw, peers, back, owners, g, census, chartFromWiring, SphereField, rational };
