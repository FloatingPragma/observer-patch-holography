/** Independent bounded archive and Collider audit. Run with Node and the release mounted. */
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { closeSync, openSync, readFileSync, readSync, statSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const release = '20261203-electric-seams-v1';
const run = 'level202-r7904';
const archive = process.argv[2] ?? `/Volumes/My Passport/OPH Universes/Reciprocal Seam/${release}/observations/${run}`;
const collider = process.argv[3] ?? resolve(here, '../../../../../../../large-defect-collider/docs/LSS');
const json = name => JSON.parse(readFileSync(join(here, name)));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const manifestBytes = readFileSync(join(archive, 'manifest.json'));
const manifest = JSON.parse(manifestBytes);
assert.equal(sha(manifestBytes), 'c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac');
assert.equal(manifest.run, run);
assert.equal(manifest.release, release);

const wasm = readFileSync(join(collider, 'engine/lss.wasm'));
assert.equal(sha(wasm), 'a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const { materialTerms, ElectricField, rational, showFraction } =
  await import(pathToFileURL(join(collider, 'electric-field.js')));
const loop = json('loop-return.json');
const work = json('separation-work.json');
const electric = json('electric-separation.json');
const clock = json('relay-clock.json');
const weight = json('load-weight.json');
const cell = json('../blind-endpoint-predictions.json').local_icosahedron_edges;
for (const receipt of [loop, work, electric]) {
  assert.deepEqual([receipt.run, receipt.release, receipt.native_manifest_sha256], [run, release, sha(manifestBytes)]);
}

const widths = { 'neighbors.u32': 12, 'reverse.u8': 3, 'ports.u8': 3, 'rows.u8': 48, 'electric.i8': 8, 'keys.u64': 8 };
const descriptors = new Map();
for (const [name, width] of Object.entries(widths)) {
  const path = join(archive, 'material', name);
  const file = manifest.files[`${run}/material/${name}`];
  assert.equal(file.bytes, width * manifest.owners);
  assert.equal(statSync(path).size, file.bytes);
  descriptors.set(name, openSync(path, 'r'));
}
function row(owner, name) {
  const width = widths[name];
  assert(Number.isInteger(owner) && owner >= 0 && owner < manifest.owners);
  const data = Buffer.alloc(width);
  assert.equal(readSync(descriptors.get(name), data, 0, width, owner * width), width);
  if (name === 'neighbors.u32') return [0, 4, 8].map(i => data.readUInt32LE(i));
  if (name === 'keys.u64') return data.readBigUInt64LE();
  if (name === 'electric.i8') return Array.from(data, byte => byte < 128 ? byte : byte - 256);
  return [...data];
}
const seam = (a, b) => a < b ? [a, b] : [b, a];
const key = (a, b) => seam(a, b).join(',');
const legs = (route, closed = false) => route.slice(0, closed ? route.length : -1)
  .map((a, i) => [a, route[(i + 1) % route.length]]);
function contact(owner, peer) {
  const slot = row(owner, 'neighbors.u32').indexOf(peer);
  assert(slot >= 0);
  const back = row(owner, 'reverse.u8')[slot];
  assert.equal(row(peer, 'neighbors.u32')[back], owner);
  assert.equal(row(peer, 'reverse.u8')[back], slot);
  const first = row(owner, 'rows.u8');
  const second = row(peer, 'rows.u8');
  const grant = first[22] === 1 && first[23] === slot ? first[24]
    : second[22] === 1 && second[23] === back ? second[24] ^ 1 : null;
  return {
    owner, peer, slot, back, mouth: row(owner, 'ports.u8')[slot],
    arrival_mouth: row(peer, 'ports.u8')[back], primary_word: first[4 + slot],
    facing_primary_word: second[4 + back], signed_booked_chart_if_measured: grant,
    enrolled: Boolean((first[7] >> slot) & (second[7] >> back) & 1),
  };
}
function face(start, first) {
  const walk = [];
  let a = start, b = first;
  do {
    assert(!walk.includes(a));
    walk.push(a);
    const { back } = contact(a, b);
    [a, b] = [b, row(b, 'neighbors.u32')[(back + 1) % 3]];
  } while (a !== start || b !== first);
  return walk;
}
const faceId = nodes => [...nodes].sort((a, b) => a - b).join(',');
function border(faces) {
  const remaining = new Map();
  for (const cycle of faces.values()) {
    for (const [a, b] of legs(cycle, true)) {
      if (remaining.has(key(a, b))) remaining.delete(key(a, b));
      else remaining.set(key(a, b), [a, b]);
    }
  }
  return remaining;
}
function survey(edges, origin) {
  const neighbours = new Map();
  for (const [a, b] of edges) {
    for (const [from, to] of [[a, b], [b, a]]) {
      if (!neighbours.has(from)) neighbours.set(from, []);
      neighbours.get(from).push(to);
    }
  }
  const known = new Map([[origin, [origin]]]);
  const queue = [origin];
  for (let i = 0; i < queue.length; i++) {
    const here = queue[i];
    for (const to of neighbours.get(here).sort((a, b) => a - b)) {
      if (known.has(to)) continue;
      known.set(to, [...known.get(here), to]);
      queue.push(to);
    }
  }
  return known;
}

const home = 48006002, donor = 48006004;
const original = contact(home, donor);
assert.deepEqual([original.slot, original.back, original.mouth, original.arrival_mouth], [1, 0, 8, 10]);
for (const [owner, slot, expected] of [[home, original.slot, 1], [donor, original.back, -1]]) {
  const flux = row(owner, 'electric.i8');
  assert.deepEqual([flux[3] - flux[slot], flux[4] - flux[slot]], [expected, 0]);
}

// Derive the region from the archived rotation system and mutual enrollment before reading its receipt.
const star = new Map();
for (const owner of [home, donor]) {
  for (const peer of row(owner, 'neighbors.u32')) {
    const cycle = face(owner, peer);
    star.set(faceId(cycle), cycle);
  }
}
assert.equal(star.size, 4);
const innerBorder = border(star);
assert.equal(innerBorder.size, 14);
const unavailable = [...innerBorder.values()].filter(([a, b]) => !contact(a, b).enrolled);
assert.equal(unavailable.length, 4);
for (const [a, b] of unavailable) {
  const outerFace = face(b, a);
  star.set(faceId(outerFace), outerFace);
}
assert.equal(star.size, 8);
const outerBorder = border(star);
assert.equal(outerBorder.size, 22);
const expectedFaces = [face(home, donor), face(donor, home)];
const n = loop.protocol.shots_per_independent_bank;
const probabilityLimit = Math.sqrt(Math.log(2 * 3 * 60 / loop.protocol.family_error) / (2 * n));
assert(Math.abs(loop.simultaneous_sampling_radius_probability - probabilityLimit) < 1e-9);
const settings = new Set();
for (const [index, circuit] of loop.faces.entries()) {
  const owners = circuit.owner_hops.map(hop => hop.owner);
  const boundaries = legs(owners, true);
  if (index < 2) assert.equal(faceId(owners), faceId(expectedFaces[index]));
  else {
    assert.deepEqual(new Set(boundaries.map(([a, b]) => key(a, b))), new Set(outerBorder.keys()));
    assert(owners.every(owner => owner !== home && owner !== donor));
    assert.equal(circuit.enclosed_face_count, 8);
  }
  const edgesInLift = new Set();
  let internalSteps = 0;
  for (const [i, [a, b]] of boundaries.entries()) {
    const { enrolled, ...actual } = contact(a, b);
    assert(enrolled);
    assert.deepEqual(actual, circuit.owner_hops[i]);
    const prior = circuit.owner_hops[(i + owners.length - 1) % owners.length];
    internalSteps += survey(cell, prior.arrival_mouth).get(actual.mouth).length - 1;
    edgesInLift.add(key(12 * a + actual.mouth, 12 * b + actual.arrival_mouth));
    const f = row(a, 'electric.i8');
    const post = f[7] < 0 ? f[6] : row(row(a, 'neighbors.u32')[f[7]], 'electric.i8')[6];
    assert.equal(circuit.forward_archived_owner_charges_thirds[i], post);
  }
  assert.equal(circuit.grant_edges, [2, 2, 3][index]);
  const ports = circuit.lifted_ports;
  assert.equal(ports.length, boundaries.length + internalSteps);
  assert.equal(new Set(ports.map(p => p.join(','))).size, ports.length);
  for (const [[a, p], [b, q]] of legs(ports, true)) {
    if (a === b) assert(cell.some(([x, y]) => key(x, y) === key(p, q)));
    else assert(edgesInLift.delete(key(12 * a + p, 12 * b + q)));
  }
  assert.equal(edgesInLift.size, 0);
  for (const sample of loop.samples.filter(s => s.face === index)) {
    const { direction, control, preparation } = sample;
    settings.add([index, direction, control, preparation].join(','));
    const route = direction === 1 ? ports : [ports[0], ...ports.slice(1).reverse()];
    const positive = legs(route, true).some(pair => JSON.stringify(pair) === JSON.stringify(circuit.canonical_injection_edge));
    assert.equal(sample.along_canonical_injection_edge, positive);
    assert.equal(sample.exterior_opening_winding_thirds, preparation === 'native_transfer' ? 1 : 0);
    const sign = positive ? 1 : -1;
    const exact = {
      idle: [1, 0, 1], imposed_plus_centre: [-0.5, sign*Math.sqrt(3)/2, 1],
      imposed_minus_centre: [-0.5, -sign*Math.sqrt(3)/2, 1], imposed_noncentral: [1/3, 0, 1/9],
      which_way_marked: [0, 0, 1],
    }[control];
    const computed = [...sample.predicted_XY, sample.predicted_singlet_probability];
    computed.forEach((v, i) => assert(Math.abs(v - exact[i]) < 4e-5));
    const probabilities = [(1 + computed[0])/2, (1 + computed[1])/2, computed[2]];
    probabilities.forEach((v, i) => assert(Math.abs(sample.plus_clicks_XY_and_singlet[i]/n - v) <= probabilityLimit));
    sample.measured_XY.forEach((v, i) => assert(Math.abs(v - (2*sample.plus_clicks_XY_and_singlet[i]/n - 1)) < 1e-12));
  }
}
assert.equal(settings.size, 60);
// Reconstruct physical rotations with the independently registered twelve-port permutations.
// A non-identity involution in SO(3) has eigenvalues (1,-1,-1), fixing its normalized trace.
const register = readFileSync(resolve(here, '../../../coupled/gauge/atomic-rechart.json'));
assert.equal(sha(register), loop.local_chart_check.register_sha256);
const group = JSON.parse(register).port_maps_and_native_word_witnesses.map(x => x.map);
const identity = group.find(g => g.every((x,i) => x === i));
const compose = (left,right) => right.map(x => left[x]);
const inverse = g => identity.map(x => g.indexOf(x));
function pointed(packet, selected) {
  const choices = group.filter(g => g[selected] === 0).map(g => ({
    g, order: packet.map(x => g[x]).sort((a,b) => a-b).reduce((v,x) => 12*v+x, 0),
  })).sort((a,b) => a.order-b.order);
  assert(choices.length === 1 || choices[0].order !== choices[1].order);
  return choices[0].g;
}
const idOf = g => group.findIndex(other => other.join(',') === g.join(','));
const sibling = k => (k & ~3n) + ((k & 3n) === 3n ? 0n : 3n);
const charts = loop.active_chart_transport;
const chartBound = charts.simultaneous_sampling_radius_probability;
for (const [i, circuit] of charts.circuits.entries()) {
  const face = loop.faces[i], words = [], booked = [], siblings = [];
  for (const [j, hop] of face.owner_hops.entries()) {
    const triples = [hop.owner, hop.peer].map(a => row(a, 'ports.u8'));
    const keys = [hop.owner, hop.peer].map(a => row(a, 'keys.u64'));
    const left = pointed(triples[0], hop.mouth), right = pointed(triples[1], hop.arrival_mouth);
    const rotation = compose(inverse(right),left);
    assert.equal(rotation[hop.mouth], hop.arrival_mouth);
    const backwards = keys[0] > keys[1], code = backwards ? inverse(rotation) : rotation;
    const id = idOf(code);
    assert(id >= 0);
    const word = 2*id + Number(backwards), siblingArrows = [sibling(keys[0]) === keys[1], sibling(keys[1]) === keys[0]];
    assert.deepEqual(circuit.hop_frames[j], {owners:[hop.owner,hop.peer], mouth_triples:triples,
      selected_mouths:[hop.mouth,hop.arrival_mouth], pointed_signed_word:word,
      sibling_source_directions:siblingArrows, booked_signed_word:hop.signed_booked_chart_if_measured});
    words.push(word);
    siblings.push(siblingArrows.includes(true));
    booked.push(hop.signed_booked_chart_if_measured !== null);
  }
  for (const instrument of circuit.controls) {
    const chosen = words.map((x,j) => {
      if (instrument.setting === 'direct_pointed_geometry') return x;
      return (instrument.setting === 'deposited_grants' ? booked[j] : siblings[j]) ? x : null;
    });
    assert.deepEqual(chosen, instrument.canonical_signed_words_or_commissioned_idle);
    let net = identity;
    for (const word of chosen) {
      if (word === null) continue;
      const base = group[Math.floor(word/2)];
      net = compose(word % 2 === 0 ? base : inverse(base), net);
    }
    assert.deepEqual(compose(net,net),identity);
    const trace = idOf(net) === idOf(identity) ? 1 : -1/3;
    for (const direction of instrument.directions) {
      assert.deepEqual(direction.source_minus_blank_XY, [0,0]);
      const difference = direction.samples[0].measured_XY.map((v,j) => v-direction.samples[1].measured_XY[j]);
      difference.forEach((v,j) => assert(Math.abs(v-direction.measured_source_minus_blank_XY[j]) < 2e-12));
      for (const sample of direction.samples) {
        assert.equal(sample.opening_winding_thirds, sample.preparation === 'native_transfer' ? 1 : 0);
        assert(Math.abs(sample.predicted_XY[0]-trace) < 1e-12 && Math.abs(sample.predicted_XY[1]) < 1e-12);
        assert(Math.abs(sample.predicted_singlet_probability-trace*trace) < 1e-12);
        [(1+trace)/2, 0.5, trace*trace].forEach((p,j) => assert(Math.abs(sample.plus_clicks_XY_and_singlet[j]/n-p) <= chartBound));
      }
    }
  }
}
for (const reading of charts.attenuated_ring_controls.settings) {
  const theta = 2*Math.PI*reading.sense*reading.imposed_centre_sign/3;
  const expected = [-Math.cos(theta)/3,-Math.sin(theta)/3,1/9];
  [...reading.predicted_XY,reading.predicted_singlet_probability].forEach((v,j) => assert(Math.abs(v-expected[j]) <= 4e-5));
}
for (const tag of [1, 2, 3]) {
  const [delivery] = materialTerms(kernel, 'exchange', 4, tag);
  assert.deepEqual([delivery.left, delivery.right, delivery.changeThirds], [tag, 4, 1]);
  for (const operation of ['repair', 'exchange']) {
    const [term] = materialTerms(kernel, operation, tag, 1);
    const labels = operation === 'repair' ? [tag, 1] : [1, tag];
    assert.deepEqual([term.left, term.right, term.amplitudeHalves, term.collar, term.changeThirds], [...labels, 2, null, 0]);
  }
}

// The direct meter's two-colour contrast is one odd click per adjacent pair.
// With a fixed antisymmetric pair the octet's cross-pair mean is 1/4 and the singlet's is one.
const primitive = work.owners_stationary_home_donor.flatMap((_, i) => cell.map(([p, q]) => seam(12*i+p, 12*i+q)));
for (const edge of work.native_contacts) {
  const verified = contact(edge.owner, edge.peer);
  assert(verified.enrolled);
  assert.deepEqual([verified.slot, verified.back, verified.mouth, verified.arrival_mouth], [edge.slot, edge.back, ...edge.mouths]);
  const i = work.owners_stationary_home_donor.indexOf(edge.owner);
  const j = work.owners_stationary_home_donor.indexOf(edge.peer);
  primitive.push(seam(12*i + verified.mouth, 12*j + verified.arrival_mouth));
}
assert.deepEqual(new Set(primitive.map(pair => pair.join(','))), new Set(work.edges.map(pair => pair.join(','))));
const [fixed, second] = work.fixed_colour_sites_conjugate;
const tours = survey(primitive, fixed);
const itinerary = work.surveyed_route;
assert.deepEqual(tours.get(itinerary.at(-1)), itinerary);
const slots = itinerary.slice(1).concat(itinerary.slice(1, -1).reverse());
const [receiverSeat, donorSeat] = work.original_booked_home_donor_sites;
const fixedLower = work.fixed_lower_site_conjugate;
const asNumber = value => { const [a, b = 1] = String(value).split('/').map(Number); return a / b; };
assert.equal(weight.native_manifest_sha256, sha(manifestBytes));
assert.equal(weight.separation_receipt_sha256, sha(readFileSync(join(here, 'separation-work.json'))));
const rungEnergy = (loads, edges) => ({
  site: loads.reduce((sum,q) => sum + (q-1)**2, 0),
  bond: edges.filter(([a,b]) => loads[a]+loads[b] === 2 && loads[a] !== loads[b]).length,
});
const calibrationBefore = rungEnergy([0,2],[[0,1]]);
const calibrationAfter = rungEnergy([1,1],[[0,1]]);
for (const kind of ['site','bond']) {
  const actual = weight.standards[kind];
  const final = 2 + calibrationBefore[kind] - calibrationAfter[kind];
  assert.deepEqual(actual.weight_half_units,[2,final]);
  assert.equal(actual.secondary_load_excited, Number(final >= 4));
}
for (const [arm, readings] of Object.entries(work.profiles)) {
  assert.deepEqual(readings.map(entry => entry.moving_site), slots);
  const conjugate = ['singlet', 'octet'].includes(arm);
  const initial = new Map(Array.from({length:36}, (_, i) => [BigInt(i), 0]));
  initial.set(BigInt(fixed), 1);
  initial.set(BigInt(receiverSeat), 4);
  initial.set(BigInt(donorSeat), 1);
  if (conjugate) {
    initial.set(BigInt(second), 2);
    initial.set(BigInt(fixedLower), 5);
  }
  const field = new ElectricField(primitive);
  let stocks = new Map(initial);
  const booked = (a, b) => field.compare(kernel, 'exchange', stocks, a, b, 0);
  booked(receiverSeat, donorSeat);
  const goToContact = itinerary.slice(1, itinerary.indexOf(receiverSeat) + 1).reverse();
  const strokes = [[receiverSeat,donorSeat], ...legs(goToContact), ...legs(slots),
    ...legs([...goToContact].reverse()), [receiverSeat,donorSeat]];
  const loads = [...initial.values()].map(x => Number(Boolean(x)));
  const rungs = {site:2,bond:2};
  const receipt = weight.routes[arm];
  assert.deepEqual(receipt.swaps.map(x => x.moving_sites),strokes);
  for (const [i,[a,b]] of strokes.entries()) {
    const before = rungEnergy(loads,primitive);
    [loads[a],loads[b]] = [loads[b],loads[a]];
    const after = rungEnergy(loads,primitive);
    for (const kind of ['site','bond']) rungs[kind] += before[kind] - after[kind];
    assert.deepEqual(receipt.swaps[i].rungs,rungs);
  }
  assert.deepEqual(receipt.final_rung,rungs);
  assert.deepEqual(receipt.secondary_loads,{site:0,bond:0});
  legs(goToContact).forEach(([a, b]) => booked(a, b));
  const atContact = new Map(stocks);
  function mean(stock, moving) {
    let total = 0, load = 0;
    const fixedColours = conjugate ? [fixed, second] : [fixed];
    for (const [a, b] of primitive) {
      const left = stock.get(BigInt(a)), right = stock.get(BigInt(b));
      if (Boolean(left) !== Boolean(right)) load++;
      let click = left !== right ? 1/2 : 0;
      if (conjugate && key(a, b) === key(fixed, second)) click = 1;
      if (fixedColours.some(x => key(a, b) === key(x, moving))) {
        click = {odd:1, even:0, independent:1/3, singlet:1, octet:1/4}[arm];
      }
      total += click;
    }
    return [8*load + total, load];
  }
  for (const [i, reading] of readings.entries()) {
    if (i) booked(slots[i - 1], slots[i]);
    const [expected, load] = mean(stocks, slots[i]);
    assert.equal(reading.load_contrast_sum, load);
    assert(Math.abs(asNumber(reading.exact_mean) - expected) < 1e-12);
    assert.equal(reading.distance_contacts, tours.get(slots[i]).length - 1);
    assert.deepEqual(reading.charge_change_thirds_by_edge, work.edges.map(([a, b]) => Number(field.read(a, b).n)));
    const observed = 8*load + reading.odd_counts_by_edge.reduce((a, b) => a + b, 0) / work.shot_count_per_edge;
    assert(Math.abs(observed - reading.observed_mean) <= 1e-8);
  }
  assert.deepEqual(stocks, atContact);
  legs([...goToContact].reverse()).forEach(([a, b]) => booked(a, b));
  booked(donorSeat, receiverSeat);
  assert.deepEqual(stocks, initial);
  assert(primitive.every(([a, b]) => field.read(a, b).n === 0n));
  for (const prediction of work.all_destination_exact_means[arm]) {
    stocks = new Map(atContact);
    const tour = tours.get(prediction.site);
    legs(tour.slice(1)).forEach(([a, b]) => booked(a, b));
    assert.equal(prediction.distance_contacts, tour.length - 1);
    assert(Math.abs(asNumber(prediction.exact_mean) - mean(stocks, prediction.site)[0]) < 1e-12);
    legs(tour.slice(1).reverse()).forEach(([a, b]) => booked(a, b));
    assert.deepEqual(stocks, atContact);
    assert(primitive.every(([a, b]) => field.read(a, b).n === 0n));
  }
}
for (const [i, comparison] of work.work_contrasts.entries()) {
  for (const [a, b] of [['odd','even'], ['singlet','octet']]) {
    const group = comparison[`${a}_minus_${b}`];
    const test = work.profiles[a][i], ref = work.profiles[b][i];
    assert.deepEqual(test.charge_change_thirds_by_edge, ref.charge_change_thirds_by_edge);
    assert.equal(asNumber(group.exact), asNumber(test.exact_mean) - asNumber(ref.exact_mean));
    assert(Math.abs(group.observed - asNumber(group.exact)) < group.simultaneous_99_radius);
  }
}

for (const cycle of electric.faces) {
  assert.equal(faceId(face(cycle[0], cycle[1])), faceId(cycle));
}
assert.equal(electric.edges.filter(([a, b]) => contact(a, b).enrolled).length, electric.enrolled_edges);
function squareSum(field) {
  let sum = rational(0);
  for (const [a, b] of electric.edges) {
    const {n, d} = field.read(a, b);
    sum = rational(sum.n*d*d + n*n*sum.d, sum.d*d*d);
  }
  return showFraction(sum);
}
const toRational = value => rational(...value.split('/').map(BigInt));
const fluxes = field => electric.edges.map(([a,b]) => showFraction(field.read(a,b)));
const owners = [...new Set(electric.edges.flat())];
assert.equal(electric.edges.length - owners.length + 1, electric.faces.length);
assert.equal(survey(electric.edges, owners[0]).size, owners.length);
for (const receipt of electric.cases) {
  const route = receipt.enrolled_route;
  assert.equal(route[0], donor);
  assert.equal(route.at(-1), receipt.receiver);
  const stock = new Map(route.map(a => [BigInt(a), 4]));
  stock.set(BigInt(donor), 2);
  const field = new ElectricField(electric.edges, electric.faces);
  for (const [a, b] of legs(route)) {
    assert(contact(a, b).enrolled);
    field.compare(kernel, 'exchange', stock, a, b, 0);
  }
  assert.deepEqual(fluxes(field), receipt.routed_pointers);
  assert.equal(squareSum(field), receipt.routed_square_sum);
  const steady = new ElectricField(electric.edges, electric.faces, electric.edges.map(([a,b], i) => [a,b,toRational(receipt.minimum_pointers[i])]));
  for (const owner of owners) assert.equal(showFraction(steady.enclosed([owner])), showFraction(field.enclosed([owner])));
  // An exact scalar potential on every edge implies orthogonality to *all* circulations.
  const potential = new Map();
  const tree = survey(electric.edges, owners[0]);
  for (const [owner, path] of tree) {
    let value = rational(0);
    for (const [a,b] of legs(path)) {
      const flux = steady.read(a,b);
      value = rational(value.n*flux.d + flux.n*value.d, value.d*flux.d);
    }
    potential.set(owner, value);
  }
  for (const [a,b] of electric.edges) {
    const tail = potential.get(a), tip = potential.get(b);
    assert.equal(showFraction(rational(tip.n*tail.d - tail.n*tip.d, tip.d*tail.d)), showFraction(steady.read(a,b)));
  }
  assert.equal(squareSum(steady), receipt.minimum_square_sum);
  for (let i = 0; i < 6; i++) {
    steady.step(rational(1,6));
    field.step(rational(1,6));
  }
  assert.deepEqual(fluxes(steady), receipt.minimum_pointers);
  assert.deepEqual(fluxes(field), receipt.free_pointers_at_one);
  assert.equal(squareSum(field), receipt.free_square_sum_at_one);
  for (let i=0; i<6; i++) field.step(rational(1,6), true);
  assert.deepEqual(fluxes(field), receipt.routed_pointers);
}

// The round-trip receipt is a genuine simulated pointer comparison. Each scheduled
// exchange advances the separate face clock once, including the deliberately withheld leg.
assert.equal(clock.native_manifest_sha256, sha(manifestBytes));
assert.equal(clock.run, run);
const clockFace = clock.clock_face_ports;
const [dialA, dialB] = clockFace;
const hand = new ElectricField(primitive, [clockFace]);
for (const [a,b] of legs(clockFace, true)) hand.write(a,b,rational(1));
const words = [['1','0']];
const h = toRational(clock.clock_step);
for (let exposure = 1; exposure <= 2*(itinerary.length-1)+1; exposure++) {
  const before = hand.read(dialA, dialB);
  hand.step(h);
  const now = hand.read(dialA, dialB);
  const velocity = rational((now.n*before.d - before.n*now.d)*h.d, now.d*before.d*h.n);
  words.push([showFraction(now), showFraction(velocity)]);
}
assert.equal(new Set(words.map(w => w.join(','))).size, words.length);
for (const [i, receipt] of clock.cases.entries()) {
  const contacts = i + 1;
  assert.deepEqual(receipt.receiver, [work.owners_stationary_home_donor[Math.floor(itinerary[contacts]/12)], itinerary[contacts]%12]);
  for (const [name, wait, acknowledged] of [['standard',0,true], ['one_extra_wait',1,true], ['first_transfer_withheld',0,false]]) {
    const reading = receipt[name], elapsed = 2*contacts+wait;
    assert.deepEqual([reading.outward_hand_read, reading.elapsed_hand_read, reading.return_hand_word], [contacts, elapsed, words[elapsed]]);
    const probe = new Map(itinerary.slice(0,contacts+1).map(x => [BigInt(x), 1]));
    probe.set(BigInt(itinerary[0]), 2);
    const transport = new ElectricField(primitive);
    const hops = legs(itinerary.slice(0,contacts+1)).slice(acknowledged ? 0 : 1);
    for (const [a,b] of hops) transport.compare(kernel, 'exchange', probe, a, b, 0);
    assert.equal(probe.get(BigInt(itinerary[contacts])) === 2, reading.remote_tag_acknowledged);
    for (const [a,b] of hops.reverse()) transport.compare(kernel, 'exchange', probe, b, a, 0);
    assert.equal(probe.get(BigInt(itinerary[0])), 2);
    assert.equal(reading.timed_echo, acknowledged ? elapsed : null);
  }
}
const detached = json('single-end-loop.json');
assert.equal(detached.native_manifest_sha256, sha(manifestBytes));
assert.equal(detached.chart_menu_sha256, sha(register));
const corridor = detached.separating_ports;
const packet = ([owner,port]) => 12*owner+port;
const itineraryOwners = [donor,home,48006007,48005995,48005996];
const recipient = itineraryOwners.at(-1);
function physicalLeg(a, b) {
  if (a[0] === b[0]) assert(cell.some(([x,y]) => key(x,y) === key(a[1],b[1])));
  else {
    const border = contact(a[0],b[0]);
    assert(border.enrolled);
    assert.deepEqual([border.mouth,border.arrival_mouth],[a[1],b[1]]);
  }
}
for (const [a,b] of legs(corridor)) physicalLeg(a,b);
assert.deepEqual(detached.source_gateways,legs(itineraryOwners).map(([a,b]) => contact(a,b)));
const realized = detached.source_gateways.filter(x => x.signed_booked_chart_if_measured !== null);
assert.deepEqual(realized.map(x => x.owner), [donor]);
const regionSeeds = {donor_star:[donor], original_outer:[home,donor], receiver_star:[recipient], whole_pair:itineraryOwners};
function grownRegion(centers) {
  const faces = new Map();
  for (const a of centers) {
    for (const b of row(a,'neighbors.u32')) {
      const f = face(a,b);
      faces.set(faceId(f),f);
    }
  }
  while (true) {
    const bd = border(faces);
    const missing = [...bd.values()].filter(([a,b]) => !contact(a,b).enrolled);
    if (!missing.length) return {faces,bd};
    for (const [a,b] of missing) {
      const outside = face(b,a);
      faces.set(faceId(outside),outside);
    }
  }
}
function ownerCuts(inventory) {
  return [...inventory].sort((a,b) => a-b).flatMap(a => row(a,'neighbors.u32')
    .filter(b => !inventory.has(b)).map(b => [a,b]));
}
function historicCut(a,b) {
  const h = contact(a,b);
  const pa = row(a,'electric.i8')[h.slot], pb = row(b,'electric.i8')[h.back];
  return {native:h.enrolled && pa !== -128 && pb !== -128 && pa === -pb, pa, pb};
}
function completeInventory(start) {
  const owners = new Set(start), queue = [...start];
  for (let i=0; i<queue.length; i++) {
    const a = queue[i];
    for (const b of row(a,'neighbors.u32')) {
      if (owners.has(b) || historicCut(a,b).native) continue;
      owners.add(b);
      queue.push(b);
    }
  }
  return owners;
}
const crossingChange = (a,b) => {
  if (legs(itineraryOwners).some(([source,target]) => a===source && b===target)) return -1;
  if (legs(itineraryOwners).some(([source,target]) => b===source && a===target)) return 1;
  return 0;
};
function auditEnrolledCut(panel,original) {
  const enrolled = completeInventory(original);
  assert.deepEqual(new Set(panel.owners),enrolled);
  assert.deepEqual(new Set(panel.absorbed_missing_pointer_neighbours),new Set([...enrolled].filter(a => !original.has(a))));
  assert.deepEqual(panel.crossings.map(x => [x.inner,x.outer]), ownerCuts(enrolled));
  let total = 0;
  for (const crossing of panel.crossings) {
    const {inner:a,outer:b} = crossing;
    const h = contact(a,b), {pa,pb,native} = historicCut(a,b);
    assert(native);
    const delta = crossingChange(a,b), opposite = delta === 0 ? 0 : -delta;
    assert.deepEqual([crossing.inner_slot,crossing.outer_slot],[h.slot,h.back]);
    assert.deepEqual(crossing.archived_primary_thirds,[pa,pb]);
    assert.deepEqual(crossing.replica_before_and_parked_thirds,[pa,pb]);
    assert.deepEqual(crossing.replica_after_thirds,[pa+delta,pb-delta]);
    assert.deepEqual(crossing.replica_inverse_thirds,[pa,pb]);
    assert.deepEqual(crossing.change_thirds,[delta,opposite]);
    total += delta;
  }
  assert.deepEqual([panel.change_thirds,panel.parked_change_thirds,panel.inverse_change_thirds],[total,0,0]);
}
detached.single_owner_electric_cuts.forEach((p,i) => auditEnrolledCut(p,new Set([[donor,recipient][i]])));
for (const [idx, ap] of detached.apertures.entries()) {
  const {faces,bd} = grownRegion(regionSeeds[ap.name]);
  assert.equal(faces.size,ap.faces);
  const nativeLoop = ap.owner_hops.map(h => h.owner);
  assert.deepEqual(ap.owner_hops, legs(nativeLoop,true).map(([a,b]) => contact(a,b)));
  assert.deepEqual(new Set(legs(nativeLoop,true).map(([a,b]) => key(a,b))),new Set(bd.keys()));
  const inner = new Set([...faces.values()].flat().filter(x => !nativeLoop.includes(x)));
  assert.deepEqual(inner,new Set(ap.strictly_inside));
  assert.deepEqual(ownerCuts(inner),ap.cuts);
  const reads = completeInventory(inner);
  const enrolledCut = ownerCuts(reads);
  assert.equal(reads.size,[5,9,6,20][idx]);
  assert.equal(enrolledCut.length,[7,11,8,16][idx]);
  assert(enrolledCut.every(([a,b]) => historicCut(a,b).native));
  assert.equal(Number(reads.has(recipient))-Number(reads.has(donor)),[-1,-1,1,0][idx]);
  auditEnrolledCut(ap.fully_readable_electric_inventory,inner);
  for (const crossing of ap.electric_cut_readers) {
    const a = crossing.inner, b = crossing.outer;
    const h = contact(a,b), {pa,pb,native} = historicCut(a,b);
    assert.deepEqual(crossing.archived_primary_pointer_bytes,[pa,pb]);
    assert.equal(crossing.mutually_enrolled_material_primary,h.enrolled);
    assert.equal(crossing.source_outward_thirds,crossingChange(a,b));
    assert.equal(crossing.parked_outward_thirds,0);
    if (!native) assert.deepEqual([pa,pb,crossing.source_outward_thirds],[-128,-128,0]);
  }
  const loopPorts = ap.lifted_ports;
  const circuit = legs(loopPorts,true);
  circuit.forEach(([a,b]) => physicalLeg(a,b));
  assert.equal(new Set(loopPorts.map(packet)).size,loopPorts.length);
  const ownersOnBoundary = new Set(loopPorts.map(([a]) => a));
  assert(!ownersOnBoundary.has(recipient) && !ownersOnBoundary.has(donor));
  ap.stage_pairs.forEach(([p,q]) => physicalLeg(p,q));
  const rotations = new Map();
  for (const [i,h] of ap.owner_hops.entries()) {
    const raw = ap.chart_frames[i];
    const fa = pointed(row(h.owner,'ports.u8'),h.mouth), fb = pointed(row(h.peer,'ports.u8'),h.arrival_mouth);
    const R = compose(inverse(fb),fa);
    rotations.set(key(h.owner,h.peer),R);
    const backwards = row(h.owner,'keys.u64') > row(h.peer,'keys.u64');
    assert.equal(raw.pointed_signed_word,2*idOf(backwards ? inverse(R) : R)+Number(backwards));
    assert.equal(raw.booked_signed_word,h.signed_booked_chart_if_measured);
  }
  // Preserve source and pilot separately. Each actual electronic site is checked in Collider
  // on every source / reference colour basis term. Reversal also restores all seam records.
  const gates = [...legs(corridor), ...circuit, ...ap.stage_pairs];
  const edges = [...new Map(gates.map(([a,b]) => [key(packet(a),packet(b)),seam(packet(a),packet(b))])).values()];
  for (const [prep,supplied] of [['source',true],['blank',false]]) {
    for (const label of [1,2,3]) for (const pilot of [1,2,3]) {
      const stocks = new Map(loopPorts.map(p => [BigInt(packet(p)),1]));
      for (const seat of corridor) stocks.set(BigInt(packet(seat)),4);
      for (const [,standby] of ap.stage_pairs) stocks.set(BigInt(packet(standby)),1);
      stocks.set(BigInt(packet(corridor[0])),label);
      stocks.set(BigInt(packet(loopPorts[0])),pilot);
      const initial = new Map(stocks);
      const field = new ElectricField(edges);
      const swap = (a,b) => field.compare(kernel,'exchange',stocks,packet(a),packet(b),0);
      const path = legs(corridor).slice(supplied ? 0 : 1);
      path.forEach(([a,b]) => swap(a,b));
      const ownerFlux = new Map();
      for (const [x,y] of edges) {
        const a = Math.floor(x/12), b = Math.floor(y/12);
        if (a===b) continue;
        const flux = Number(field.read(x,y).n);
        ownerFlux.set([a,b].join(','),flux);
        ownerFlux.set([b,a].join(','),flux === 0 ? 0 : -flux);
      }
      const signedCut = cut => cut.map(pair => ownerFlux.get(pair.join(',')) ?? 0);
      assert.deepEqual(signedCut(ap.cuts),ap[prep].cut_outward_differences_thirds);
      assert.equal(signedCut(enrolledCut).reduce((a,b) => a+b,0),ap[prep].cut_sum_thirds);
      assert.deepEqual(enrolledCut.filter(([a,b]) => !historicCut(a,b).native),[]);
      const prior = new Map(stocks);
      const preflux = edges.map(([a,b]) => showFraction(field.read(a,b)));
      ap.stage_pairs.forEach(([a,b]) => swap(a,b));
      for (const route of [circuit, legs([loopPorts[0],...loopPorts.slice(1).reverse()],true)]) {
        const staged = new Map(stocks);
        const matched = edges.map(([a,b]) => showFraction(field.read(a,b)));
        route.forEach(([a,b]) => swap(a,b));
        assert.deepEqual(stocks,staged);
        assert.deepEqual(edges.map(([a,b]) => showFraction(field.read(a,b))),matched);
      }
      [...ap.stage_pairs].reverse().forEach(([a,b]) => swap(b,a));
      assert.deepEqual(stocks,prior);
      assert.deepEqual(edges.map(([a,b]) => showFraction(field.read(a,b))),preflux);
      [...path].reverse().forEach(([a,b]) => swap(b,a));
      assert.deepEqual(stocks,initial);
      assert(edges.every(([a,b]) => field.read(a,b).n === 0n));
    }
  }
  for (const entry of ap.samples) {
    let net = identity;
    for (const h of ap.owner_hops) {
      if (entry.setting === 'direct_pointed' || (entry.setting === 'deposited_grants' && h.signed_booked_chart_if_measured !== null)) {
        net = compose(rotations.get(key(h.owner,h.peer)),net);
      }
    }
    assert.deepEqual(compose(net,net),identity);
    const visibility = idOf(net) === idOf(identity) ? 1 : -1/3;
    const sign = entry.setting === 'imposed_plus_centre' ? 1 : entry.setting === 'imposed_minus_centre' ? -1 : 0;
    const angle = sign*entry.direction*2*Math.PI/3;
    const prediction = [visibility*Math.cos(angle),visibility*Math.sin(angle),visibility**2];
    for (const sample of entry.samples) {
      const observed = [...sample.predicted_XY,sample.predicted_singlet_probability];
      observed.forEach((v,j) => assert(Math.abs(v-prediction[j]) <= 4e-5));
      [(1+observed[0])/2,(1+observed[1])/2,observed[2]].forEach((p,j) =>
        assert(Math.abs(sample.plus_clicks_XY_and_singlet[j]/n - p) <= detached.simultaneous_99_probability_radius));
    }
    assert.deepEqual(entry.theoretical_source_minus_blank_XY,[0,0]);
    assert(entry.measured_source_minus_blank_XY.every(v => Math.abs(v) < detached.simultaneous_99_difference_XY_radius));
  }
}
descriptors.forEach(closeSync);
console.log('Verified the three opening loops, four loops on detached endpoints, signed charts and both rotation quadratures, the sharp action on all source and pilot basis words, and all commissioned electric, material, weight and relay-clock comparisons in Collider WASM/JS.');
