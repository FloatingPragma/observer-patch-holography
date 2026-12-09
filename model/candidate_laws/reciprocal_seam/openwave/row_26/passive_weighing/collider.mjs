// Reconstruct the herald, four dressed preparations and passive charge reader on the Collider.
import assert from "node:assert/strict";
import { createHash } from "node:crypto";
import { readFileSync, writeFileSync } from "node:fs";
import { resolve } from "node:path";
import { pathToFileURL } from "node:url";

const [root, ...options] = process.argv.slice(2);
const write = options[0] === "--write";
if (write) options.shift();
if (!root || !(options.length === 0 || (options.length === 2 && options[0] === "--manifest"))) {
  throw new Error("Usage: node collider.mjs COLLIDER [--write] [--manifest RUN_MANIFEST]");
}
const asset = path => resolve(root, "docs/LSS", path);
const hash = bytes => createHash("sha256").update(bytes).digest("hex");
const cameraBytes = readFileSync(asset("data/player-electric/face.json"));
const kernelBytes = readFileSync(asset("engine/lss.wasm"));
const reader = readFileSync(asset("electric-field.js"), "utf8").replaceAll("\r\n","\n");
const cameraHash = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4";
const manifestHash = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47";
assert.equal(hash(cameraBytes), cameraHash);
assert.equal(hash(kernelBytes), "a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0");
assert.equal(hash(reader), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const camera = JSON.parse(cameraBytes);
if (options.length) {
  const manifest = readFileSync(options[1]);
  assert.equal(hash(manifest), manifestHash);
  for (const digest of [camera.material_sha256, camera.journal_sha256]) assert(manifest.includes(digest));
}
const previous = JSON.parse(readFileSync(new URL("../tagged_mass_response/readings.json", import.meta.url)));
assert.equal(camera.release, "20261203-electric-seams-v1");
assert.equal(camera.run, "level202-r3000");
assert.equal(previous.release, camera.release);
assert.equal(previous.run, camera.run);
assert.equal(previous.manifest_sha256, manifestHash);
assert.equal(previous.camera_sha256, cameraHash);
const rows = new Map(camera.nodes.map(row => [row[0], row]));
const { ElectricField, materialTerms, rational } = await import(pathToFileURL(asset("electric-field.js")));
const kernel = (await WebAssembly.instantiate(kernelBytes)).instance.exports;
const ascending = (a,b) => a-b;

function neighbours(owner) {
  const row = rows.get(owner);
  return row[4].filter((peer, i) => {
    const back = row[5][i], other = rows.get(peer);
    assert(other, "A required source or chamber contact lies outside the camera");
    assert.equal(other[4][back], owner);
    assert.equal(other[5][back], i);
    const live = (row[6][i] >> 4) !== 3;
    assert.equal((other[6][back] >> 4) !== 3, live);
    if (live) assert.equal(other[8][back] + row[8][i], 0);
    return live;
  }).sort(ascending);
}

function incident(owners) {
  const edges = new Map();
  for (const a of owners) for (const b of neighbours(a)) {
    const edge = [a,b].sort(ascending);
    edges.set(edge.join(","), edge);
  }
  return [...edges.values()].sort(([a,b],[c,d]) => a-c || b-d);
}

const birth = 1597149965, lower = 1597149962, park = 1597149967;
const donors = [birth,1597149957,1597149959,1597149956];
const guideOuter = 1597150002;
const sideReceivers = neighbours(lower).filter(u => u !== birth);
const neutralBasis = [park,...neighbours(park)];
const sites = [lower,birth,...sideReceivers,park,...neighbours(park).filter(u => u !== birth)];
assert.deepEqual(sites, previous.aperture_endpoint_order);
assert.equal(rows.get(birth)[6][rows.get(birth)[4].indexOf(park)], 18);
assert.deepEqual(previous.cast, {charged_owner:lower,natal_pair:[birth,park],receiver_order:[birth,...sideReceivers]});
const edges = incident([...new Set([...sites,...donors,guideOuter])]);
const bonds = edges.filter(([a,b]) => sites.includes(a) && sites.includes(b));
assert.deepEqual(bonds, previous.registered_bonds);
assert.equal(bonds.length, 6);
const covered = [...new Set(edges.flat())].sort(ascending);

function snapshot(stocks, field) {
  const positions = Array(5);
  for (const [site, stock] of stocks) if (stock) {
    assert(stock >= 1 && stock <= 5 && positions[stock-1] === undefined);
    positions[stock-1] = Number(site);
  }
  assert.equal(new Set(positions).size,5);
  assert(!positions.includes(undefined));
  const flux = edges.map(([a,b]) => {
    const value = field.read(a,b);
    assert.equal(value.d,1n);
    return Number(value.n);
  });
  return {positions,flux};
}

function materialize(word) {
  const stocks = new Map(covered.map(u => [BigInt(u), 0]));
  word.positions.forEach((u,i) => stocks.set(BigInt(u),i+1));
  const initial = edges.map(([a,b],i) => [a,b,rational(word.flux[i])]);
  return [stocks,new ElectricField(edges,[],initial)];
}

function exchange(stocks, field, a, b) {
  const x = stocks.get(BigInt(a)), y = stocks.get(BigInt(b));
  assert.equal(kernel.electric_term_count(1,x,y),1);
  const {term} = field.compare(kernel,"exchange",stocks,a,b,0);
  assert.deepEqual([term.left,term.right,term.amplitudeHalves],[y,x,2]);
  assert.deepEqual([term.coin,term.collar],[null,null]);
  for (const u of [a,b]) {
    assert.equal(field.enclosed([u]).n, BigInt(kernel.electric_charge_thirds(stocks.get(BigInt(u)))));
  }
}

function opening(destination) {
  const stocks = new Map(covered.map(u => [BigInt(u),0]));
  stocks.set(BigInt(birth),6);
  donors.slice(1).forEach((u,i) => stocks.set(BigInt(u),i+1));
  const field = new ElectricField(edges,[],donors.slice(1).map((u,i) => [donors[i],u,rational(i-3)]));
  const terms = materialTerms(kernel,"repair",6,0);
  assert.equal(terms.length,4);
  const branches = terms.map((term,i) => [term,i]).filter(([t]) => t.left===5 && t.right===4 && t.coin===0);
  assert.equal(branches.length,1);
  const {term} = field.compare(kernel,"repair",stocks,birth,park,branches[0][1]);
  assert.deepEqual([term.collar,term.amplitudeHalves,term.changeThirds],[2,-1,0]);
  exchange(stocks,field,birth,lower);
  if (destination !== park) exchange(stocks,field,park,destination);
  return snapshot(stocks,field);
}

const words = neutralBasis.map(opening);
const wordKey = word => JSON.stringify([word.positions,word.flux]);
function column(word, active) {
  const [stocks] = materialize(word);
  const outcomes = [];
  let load = 0;
  for (const [a,b] of active) {
    const x = stocks.get(BigInt(a)), y = stocks.get(BigInt(b));
    if (x === y) continue;
    load += 8*Number((x === 0) !== (y === 0));
    const [branch,field] = materialize(word);
    exchange(branch,field,a,b);
    outcomes.push(snapshot(branch,field));
  }
  // The declared material action is 8 times the squared load contrast
  // plus (I-S)/2 on each live contact; the signed swap S comes from the kernel.
  return {diagonal:2*load+outcomes.length,outcomes};
}
const original = words.map(word => column(word,incident(word.positions)));
const fullMaterialTwice = words.map((w,i) => original.map(({diagonal,outcomes},j) =>
  Number(i === j)*diagonal-outcomes.filter(v => wordKey(v)===wordKey(w)).length));
words.forEach((w,i) => {
  const name = neutralBasis[i] === park ? "park" : String(neutralBasis[i]);
  assert.equal(fullMaterialTwice[i][i],2*Number(previous.variants[name].complete_material_energy));
  assert.deepEqual(w.flux,words[0].flux);
  assert.equal(w.flux.reduce((s,n) => s+n*n,0),23);
});

// For each local parity query, expose only the named neutral spoke. Occupied
// inputs have 2H = 17 I - X and the other two words have zero action.
// With a +i phase at the spoke end, a pi/2 pulse followed by the home
// occupancy query therefore reads |a_home - a_end|²/2 on every opening word.
for (const [j, end] of neutralBasis.entries()) {
  if (end === park) continue;
  assert(bonds.some(([a,b]) => a===Math.min(park,end) && b===Math.max(park,end)));
  for (const [i,word] of words.entries()) {
    const {diagonal,outcomes} = column(word,[[park,end]]);
    if (i===0 || i===j) {
      assert.equal(diagonal,17);
      assert.deepEqual(outcomes,[words[i===0 ? j : 0]]);
    } else {
      assert.equal(diagonal,0);
      assert.deepEqual(outcomes,[]);
    }
  }
}

// An isolated charge/vacancy reference hand. Expose one side bond only.
// The unaffected seams have identical electric energy on both sharp alternatives.
const referenceHand = {charged_owner:lower, side_receivers:sideReceivers, flux_before:[], flux_after:[]};
for (const side of sideReceivers) {
  const [stocks,field] = materialize(words[0]);
  const before = Number(field.read(lower,side).n);
  exchange(stocks,field,lower,side);
  const after = Number(field.read(lower,side).n);
  assert.deepEqual([before,after],[0,3]);
  const moved = snapshot(stocks,field);
  exchange(stocks,field,side,lower);
  assert.deepEqual(snapshot(stocks,field),words[0]);
  const basis = [words[0],moved];
  const material = basis.map((w,i) => {
    const {diagonal,outcomes} = column(w,[[lower,side]]);
    assert.deepEqual(outcomes,[basis[1-i]]);
    return basis.map((_,j) => i===j ? diagonal : -outcomes.length);
  });
  const electric = [[before**2/9,0],[0,after**2/9]];
  assert.deepEqual(material,[[17,-1],[-1,17]]);
  assert.deepEqual(electric,[[0,0],[0,1]]);
  referenceHand.flux_before.push(before);
  referenceHand.flux_after.push(after);
  referenceHand.material_twice = material;
  referenceHand.electric_twice = electric;
}

function closure(openingWord, active, expectedSize) {
  const queue = [openingWord], seen = new Set([wordKey(openingWord)]), columns = new Map();
  for (let i=0; i<queue.length; i++) {
    const w = queue[i], spec = column(w,active);
    columns.set(wordKey(w),spec);
    for (const next of spec.outcomes) {
      const key = wordKey(next);
      if (seen.has(key)) continue;
      seen.add(key);
      queue.push(next);
      assert(queue.length <= expectedSize, "An additional dressing or spectator escaped the chamber");
    }
  }
  assert.equal(queue.length,expectedSize);
  return {queue,columns};
}
const {queue,columns} = closure(words[0], bonds, 42);
const pairs = sites.flatMap((_,i) => sites.flatMap((__,j) => i===j ? [] : [[i,j]]));
const ordered = pairs.map(([i,j]) => {
  const matches = queue.filter(w => w.positions[4]===sites[i] && w.positions[3]===sites[j]);
  assert.equal(matches.length,1);
  assert.deepEqual(matches[0].positions.slice(0,3),donors.slice(1));
  return matches[0];
});
function generator(ordered,columns) {
  const indices = new Map(ordered.map((w,i) => [wordKey(w),i]));
  const diagonal = ordered.map(w => columns.get(wordKey(w)).diagonal);
  const exchanges = ordered.map(w => columns.get(wordKey(w)).outcomes.map(v => indices.get(wordKey(v))).sort(ascending));
  exchanges.forEach((adj,i) => {
    assert.equal(new Set(adj).size,adj.length);
    for (const j of adj) assert(exchanges[j].includes(i));
  });
  return {indices,diagonal,exchanges};
}
const {indices,diagonal,exchanges} = generator(ordered,columns);
const openings = words.map(w => indices.get(wordKey(w)));
assert(openings.every(Number.isInteger));
const sideIndices = sideReceivers.map(receiver => pairs.flatMap(([i],j) => sites[i]===receiver ? [j] : []));
// This reflection swaps only the two outer charge arms. Every prepared word is fixed.
const reflectSite = i => i===2 ? 3 : i===3 ? 2 : i;
const reflect = pairs.map(([a,b]) => pairs.findIndex(([i,j]) => i===reflectSite(a) && j===reflectSite(b)));
for (let i=0; i<pairs.length; i++) {
  assert.equal(reflect[reflect[i]],i);
  assert.equal(diagonal[reflect[i]],diagonal[i]);
  assert.deepEqual(exchanges[i].map(j => reflect[j]).sort(ascending),exchanges[reflect[i]]);
}
assert.deepEqual(openings.map(i => reflect[i]),openings);
assert.deepEqual(sideIndices[0].map(i => reflect[i]).sort(ascending),sideIndices[1]);

// Independently evolve the WASM-derived sparse columns. Shifting energy by a
// common scalar phase and splitting the booked action keep Taylor terms small.
function evolveSharp(diagonal, neighbours, index, action) {
  const size = diagonal.length;
  const bound = Math.max(...diagonal.map((d,i) => d+neighbours[i].length));
  const center = bound/2; // twice the centering energy; 0 <= 2H <= bound
  const steps = Math.ceil(action*center/2);
  const h = action/(2*steps);
  let real = Array(size).fill(0), imag = Array(size).fill(0);
  real[index]=1;
  for (let step=0; step<steps; step++) {
    let re = real, im = imag;
    const nextRe = [...real], nextIm = [...imag];
    for (let n=1; n<=24; n++) {
      const tr = Array(size), ti = Array(size);
      for (let i=0; i<size; i++) {
        let r = (diagonal[i]-center)*re[i], z = (diagonal[i]-center)*im[i];
        for (const j of neighbours[i]) {
          r -= re[j];
          z -= im[j];
        }
        tr[i] = h*z/n;
        ti[i] = -h*r/n;
        nextRe[i] += tr[i];
        nextIm[i] += ti[i];
      }
      re=tr;
      im=ti;
    }
    real=nextRe;
    imag=nextIm;
  }
  assert(Math.abs(real.reduce((total,r,i) => total+r*r+imag[i]*imag[i],0)-1)<1e-12);
  return {real,imag};
}

function probabilities(diagonal, neighbours, index, action) {
  const {real,imag} = evolveSharp(diagonal, neighbours, index, action);
  return real.map((r,i) => r*r+imag[i]*imag[i]);
}
// All 56 endpoint probabilities and count bins of Bernhard's two booked exposures.
assert.equal(previous.shots_per_panel,2**22);
const countRadius = Math.sqrt(Math.log(200*56)/(2*previous.shots_per_panel));
assert(Math.abs(previous.simultaneous_99_halfwidth-countRadius)<5.01e-11);
for (const [k,u] of neutralBasis.entries()) {
  const panels = previous.variants[u===park ? "park" : String(u)].chamber.measurements;
  assert.deepEqual(panels.map(p => p.exposure),["1/4","1/2"]);
  for (const [i,action] of [1/4,1/2].entries()) {
    const p = probabilities(diagonal,exchanges,openings[k],action);
    const panel = panels[i];
    assert.equal(panel.endpoint_counts.length,sites.length);
    assert.equal(panel.forecast.length,sites.length);
    assert(panel.endpoint_counts.every(n => Number.isInteger(n) && n>=0));
    assert.equal(panel.endpoint_counts.reduce((a,b) => a+b),previous.shots_per_panel);
    for (const j of sites.keys()) {
      const at = p.reduce((total,x,n) => total+(pairs[n][0]===j ? x : 0),0);
      assert(Math.abs(at-panel.forecast[j])<5.1e-13);
      assert(Math.abs(at-panel.endpoint_counts[j]/previous.shots_per_panel)<countRadius);
    }
  }
}

// Rebook the guide by sending the first balancing colour to its outside neighbour.
// The other two balancing colours remain parked during the joint release.
const guideInner = donors[1];
assert(neighbours(guideInner).includes(birth) && neighbours(guideInner).includes(guideOuter));
const guideWords = words.map(w => {
  const [stocks,field] = materialize(w);
  assert.equal(stocks.get(BigInt(guideInner)),1);
  assert.equal(stocks.get(BigInt(guideOuter)),0);
  const before = field.read(guideInner,guideOuter);
  exchange(stocks,field,guideInner,guideOuter);
  assert.equal(field.read(guideInner,guideOuter).n-before.n,-1n);
  return snapshot(stocks,field);
});
const guideSites = [...sites,guideInner,guideOuter].sort(ascending);
const guideBonds = edges.filter(([a,b]) => guideSites.includes(a) && guideSites.includes(b));
assert.equal(guideBonds.length,8);
const expanded = closure(guideWords[0],guideBonds,504);
// Lexicographic (colour 1, upper 4, lower 5) positions fix a cross-language ordering.
const guideOrder = expanded.queue.sort((a,b) =>
  a.positions[0]-b.positions[0] || a.positions[3]-b.positions[3] || a.positions[4]-b.positions[4]);
const triples = guideOrder.map(w => [w.positions[0],w.positions[3],w.positions[4]]);
assert.equal(new Set(triples.map(t => t.join(","))).size,504);
for (const word of guideOrder) assert.deepEqual(word.positions.slice(1,3),donors.slice(2));
const guide = generator(guideOrder,expanded.columns);
const guideOpenings = guideWords.map(w => guide.indices.get(wordKey(w)));
assert(guideOpenings.every(Number.isInteger));
const guideRows = guide.diagonal.map((d,i) => [d,...guide.exchanges[i]]);
const inGuide = guideOpenings.map(index => {
  const p = probabilities(guide.diagonal,guide.exchanges,index,2);
  return p.reduce((total,probability,n) => total + (triples[n][0]===guideInner ? probability : 0),0);
});
// With only that bond booked the original colour returns with sin^2(t/2).
for (const openingWord of guideWords) {
  const shutter = closure(openingWord,[[guideInner,guideOuter]],2);
  const gate = generator(shutter.queue,shutter.columns);
  const p = probabilities(gate.diagonal,gate.exchanges,0,2);
  assert.equal(shutter.queue[1].positions[0],guideInner);
  assert(Math.abs(p[1]-Math.sin(1)**2)<1e-14);
}
const result = {
  release:camera.release, run:camera.run, manifest_sha256:manifestHash, camera_sha256:cameraHash,
  collider_commit:"1fe8ebffd533269d62452c7ec92f0a6fc13eb150", sites, bonds, neutral_basis:neutralBasis,
  pairs, opening_indices:openings, chamber_twice_diagonal:diagonal, chamber_exchanges:exchanges,
  full_material_twice:fullMaterialTwice, side_receivers:sideReceivers, side_indices:sideIndices,
  reference_hand:referenceHand,
  guide:{sites:guideSites, bonds:guideBonds, launch:[guideInner,guideOuter], launch_current:-1,
         watched_stock:1, receiver:guideInner, action:2, opening_indices:guideOpenings,
         basis_size:guideOrder.length, columns_sha256:hash(JSON.stringify(guideRows)),
         return_probabilities:inGuide.map(x => x.toFixed(12))},
};
const fixture = new URL("./source.json", import.meta.url);
if (write) {
  writeFileSync(fixture,JSON.stringify(result)+"\n");
} else {
  const sourceBytes = readFileSync(fixture);
  assert.deepEqual(result,JSON.parse(sourceBytes));
  const receipt = JSON.parse(readFileSync(new URL("./passive.json",import.meta.url)));
  assert.equal(receipt.source_sha256,hash(sourceBytes));
  assert.equal(receipt.receiver,sideReceivers[0]);
  // Calibrate the full one-action propagator with one native input at a time,
  // then carry four wave columns sequentially through all 512 booked actions.
  const unitary = pairs.map((_,j) => evolveSharp(diagonal,exchanges,j,1));
  const advance = ({real,imag}) => {
    const r = Array(pairs.length).fill(0), z = Array(pairs.length).fill(0);
    for (const [j,u] of unitary.entries()) for (let i=0; i<pairs.length; i++) {
      r[i] += u.real[i]*real[j] - u.imag[i]*imag[j];
      z[i] += u.real[i]*imag[j] + u.imag[i]*real[j];
    }
    return {real:r,imag:z};
  };
  const actions = receipt.booked_actions;
  assert.equal(actions.length,9);
  assert(actions.every((t,i) => Number.isSafeInteger(t) && t>0 && (i===0 || actions[i-1]<t)));
  const weights = receipt.identity_and_arrival_weights.map(text => {
    const [num,den=1] = text.split("/").map(Number);
    assert(Number.isSafeInteger(num) && Number.isSafeInteger(den) && den>0);
    return num/den;
  });
  assert.equal(weights.length,actions.length+1);
  let states = openings.map(index => ({
    real:pairs.map((_,i) => Number(i===index)), imag:pairs.map(() => 0)
  }));
  const reconstructed = openings.map((_,i) => openings.map((__,j) => [i===j ? weights[0] : 0,0]));
  for (let t=1; t<=actions.at(-1); t++) {
    states = states.map(advance);
    const k = actions.indexOf(t);
    if (k<0) continue;
    for (const [i,a] of states.entries()) for (const [j,b] of states.entries()) {
      let r=0, z=0;
      for (const n of sideIndices[0]) {
        r += a.real[n]*b.real[n] + a.imag[n]*b.imag[n];
        z += a.real[n]*b.imag[n] - a.imag[n]*b.real[n];
      }
      reconstructed[i][j][0] += weights[k+1]*r;
      reconstructed[i][j][1] += weights[k+1]*z;
    }
  }
  // Compare the entire calibrated energy effect, including imaginary coherences.
  // This floating-point cross-check is independent of the rational error certificate.
  const maxRowError = Math.max(...reconstructed.map((row,i) =>
    row.reduce((sum,[r,z],j) => sum + Math.abs(r-fullMaterialTwice[i][j]/2) + Math.abs(z),0)));
  assert(maxRowError<1e-8,`Passive charge weighting misses the source energy by ${maxRowError}`);
  console.log(`Nine Collider charge effects give the original energy within ${maxRowError.toExponential(3)} contact units (row-sum discrepancy).`);
}
console.log("Collider verified the four source energies, both passive charge receivers, all 56 sharp probability bins, and the 504-word exterior guide.");
