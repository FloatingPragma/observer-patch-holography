// Run from RER with node .../original_flag/replay.mjs ../large-defect-collider [observations/level1].
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [collider, archive] = process.argv.slice(2);
const root = resolve(collider, 'docs/LSS');
const digest = b => createHash('sha256').update(b).digest('hex');
const receipt = readFileSync(new URL('../../row_04/released_memory/readings.json', import.meta.url));
assert.equal(digest(receipt), '51b34333700a8ad931dc010a9810923acad6c9956abf67223e0ed2ac6b24195b');
const {release, level, seed, manifest_sha256, archive_sha256, results, kernel: hashes} = JSON.parse(receipt);
if (archive) {
  assert.equal(digest(readFileSync(resolve(archive,'manifest.json'))), manifest_sha256);
  assert.equal(digest(readFileSync(resolve(archive,`level${level}-seed${seed}.npz`))), archive_sha256);
}
const pinned = {
  'engine/lss.wasm': hashes['docs/LSS/engine/lss.wasm'],
  'work-bay.js': 'abfa5923c5220871ef23eeda3f6d88d944118a27357dccba313391328d6d8f9f',
  'bay-census.js': '20c05df190b4242c80c231ce1c6efe9770b3cd69973cfa74908f7c5b6306a9e7',
  'electric-field.js': '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6',
};
for (const [path,hash] of Object.entries(pinned)) {
  assert.equal(digest(readFileSync(resolve(root,path))), hash, path);
}
const kernel = (await WebAssembly.instantiate(readFileSync(resolve(root,'engine/lss.wasm')))).instance.exports;
const load = path => import(pathToFileURL(resolve(root,path)));
const {materialTerms} = await load('electric-field.js');
const {strictBirths, mountedBirth, Num, Mat, ORIENTATIONS} = await load('work-bay.js');
const {strictOnlyBay, strictColumnEcho, phaseGate, applyGate, CMat, recordReadComplex} = await load('bay-census.js');
const contacts = strictBirths(level, seed);
assert.deepEqual(contacts.map(b => b.owners), results.map(b => b.owners));
const [test, peer] = contacts;
assert.deepEqual([test.owners,peer.owners], [[1,3],[10,11]]);

// Leave the electric assignment free. The material call itself returns the
// four amplitudes and stock words, never a preselected pair of flag outcomes.
function write(orientation, opening, k, total) {
  const pair = ORIENTATIONS[orientation], [a,b] = pair;
  const q = new Map([[0,0],[4,-k],[5,k-total],[6,-total]]);
  function lift(l,r,f,t) {
    const z = f + q.get(t.left) - q.get(l);
    assert.equal(q.get(r)+f, q.get(t.right)+z);
    if (k===0 && total===12) assert.equal(z-f, 4*t.changeThirds);
    return z;
  }
  function swap([l,r,f]) {
    const terms = materialTerms(kernel,'exchange',l,r);
    assert.equal(terms.length,1);
    const [t] = terms;
    assert.deepEqual([t.left,t.right,t.amplitudeHalves],[r,l,2]);
    return [r,l,lift(l,r,f,t)];
  }
  const terms = materialTerms(kernel,'repair',a,b);
  assert.equal(terms.length,4);
  const W = new Mat(4,1);
  const words = terms.map((t,i) => {
    W.set(i,0,new Num(BigInt(t.amplitudeHalves),0n,2n));
    const out = [t.left,t.right,lift(a,b,opening,t)];
    const next = swap(out);
    assert.deepEqual(swap(next),out);
    return {coin:t.coin, collar:t.collar, left:t.left, right:t.right, halves:t.amplitudeHalves,
      change:out[2]-opening, afterSwap:next[2]-opening};
  });
  assert.equal(new Set(words.map(t=>[t.coin,t.left,t.right].join())).size,4);
  assert.ok(W.t().mul(W).equals(Mat.eye(1)));
  for (const t of words) {
    assert.deepEqual([t.left,t.right].sort(),[4,5]);
    assert.equal(Math.abs(t.halves),1);
    assert.equal(t.change+t.afterSwap, a===6 ? total : 0-total);
    assert.ok(words.some(u=>u.coin===t.coin && u.left===t.right && u.change===t.afterSwap));
  }
  const base = {pair, incomingFlux:opening, inputs:[[a,b,opening]], W,
    G:Mat.diag([1,0,0,0,0]), dims:{blank:1,written:4,echo:5}};
  const {J,Q,beta} = strictColumnEcho(base);
  const birth = beta.mul(beta.t());
  assert.ok(Q.equals(birth) && J.mul(J).equals(Mat.eye(5)));
  return {base:{...base,J,Q,birth}, words};
}

// Memoize identical exact matrix programs only after evaluating each
// comparator on every term. The blank is included, even for a new comparator.
const library = new Map();
function instrument({base,words}, compare) {
  const bits = [compare(0,0), ...words.map(t=>compare(t.change,t.afterSwap))].map(Number);
  const key = words.map(t=>t.halves>0?'+':'-').join('') + '/' + bits.join('');
  if (!library.has(key)) library.set(key, observe({...base,F:Mat.diag(bits)}));
  return key;
}
function observe(bay) {
  function read(rho,setting='phase') {
    const branches = recordReadComplex(bay,setting,rho);
    assert.equal(branches.length,2);
    assert.equal(String(branches[0].probability.add(branches[1].probability)), '1');
    return String(branches.find(b=>b.hit).probability);
  }
  const initial = CMat.real(bay.birth);
  const gate = phaseGate(bay,'pi/2'); // Only the actual pointer circuits R and published.
  const once = applyGate(gate,initial);
  const copied = applyGate(gate,initial,{published:true});
  return {flag:read(initial,'flux'), echo:[read(initial),read(once),read(applyGate(gate,once))],
    copiedThenPrivate:read(applyGate(gate,copied))};
}
const scans = [];
for (const end of [0,1]) {
  const {orientation} = mountedBirth(test,end);
  const peerView = mountedBirth(peer,end);
  const admitted = observe(strictOnlyBay({kernel,orientation}));
  const grid = [];
  for (const [total,k] of [...Array.from({length:37},(_,i)=>[12,i-12]),[0,0],[0,3]]) {
    const row = {total,k};
    for (const f of [0,17]) {
      const target = write(orientation,f,k,total);
      const other = write(peerView.orientation,f,k,total);
      const original = instrument(target,x=>x===0);
      // The extra query acts only on written words. It leaves the blank
      // alone, so its two changes there are both zero. swap² was checked
      // on all written words above. A private copy is erased after undo.
      const swapped = instrument(target,(x,z)=>Math.abs(x)<Math.abs(z));
      const peerKeys = other.words.map(t=>instrument(target,x=>Math.abs(x)===Math.abs(t.change)));
      const keys = {original,swapped,peerKeys};
      if (f===0) Object.assign(row,keys);
      else assert.deepEqual(keys,{original:row.original,swapped:row.swapped,peerKeys:row.peerKeys});
      if (k===0 && total===12) assert.deepEqual(library.get(original),admitted);
    }
    grid.push(row);
  }
  scans.push({orientation,admitted,terms:write(orientation,0,0,12).words,grid});
}
console.log(JSON.stringify({release,level,seed,manifest_sha256,archive_sha256,contacts,
  openings:[0,17],programs:Object.fromEntries(library),scans},null,2)
  .replace(/\{\s+"total"[^{}]*\}/g,m=>JSON.stringify(JSON.parse(m))));
