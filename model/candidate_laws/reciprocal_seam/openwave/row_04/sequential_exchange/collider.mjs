// Enumerate a four-owner instrument by propagating amplitudes on complete electric words.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {parseArgs} from 'node:util';
import {pathToFileURL} from 'node:url';

const {values: args} = parseArgs({options: {
  'ldc-root': {type: 'string'}, verify: {type: 'boolean'}, record: {type: 'boolean'},
}});
if (!args['ldc-root'] || Boolean(args.verify) === Boolean(args.record)) {
  throw new Error('Supply --ldc-root PATH and exactly one of --record or --verify.');
}
const read = name => readFileSync(new URL(name, import.meta.url));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
const protocolBytes = read('protocol.json');
const protocol = JSON.parse(protocolBytes);
const ldc = name => pathToFileURL(resolve(args['ldc-root'], 'docs/LSS', name));
const wasm = readFileSync(ldc('engine/lss.wasm'));
assert.equal(sha(wasm), protocol.wasm_sha256);
assert.equal(sha(readFileSync(ldc('electric-field.js'))), protocol.electric_js_sha256);
const moduleInfo = JSON.parse(readFileSync(ldc('engine/module.json')));
assert.equal(moduleInfo.electric_pin, protocol.electric_pin);
assert.equal(moduleInfo.sha256, protocol.wasm_sha256);
const {materialTerms} = await import(ldc('electric-field.js'));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
assert.equal(kernel.electric_abi_version(), 1);

const manifest = read('../../../runs/' + protocol.cut + '/manifest.json');
const aperture = read('../phase-aperture.json');
assert.equal(sha(manifest), protocol.manifest_sha256);
assert.equal(sha(aperture), protocol.aperture_sha256);
assert.equal(JSON.parse(manifest).release, protocol.release);
const chart = JSON.parse(aperture);
assert.equal(chart.run, protocol.cut);
assert.equal(chart.manifest_sha256, protocol.manifest_sha256);
const links = protocol.owners_C_A_B_D.slice(1).map((b, i) => {
  const a = protocol.owners_C_A_B_D[i];
  return chart.gateways.find(edge => edge[0] === Math.min(a,b) && edge[1] === Math.max(a,b));
});
assert.deepEqual(links.map(edge => edge.slice(2)), [[25,1,4,0],[16,24,18,0],[17,9,6,0]]);

// A ket is a map from the four stocks and three oriented link readings to complex
// amplitudes. Collider amplitudes and the selected half exposures are dyadic.
const up = 4, down = 5;
const norm = ket => [...ket.values()].reduce((s, {re, im}) => s + re*re + im*im, 0);
function add(ket, word, re, im) {
  const key = word.join(',');
  const prior = ket.get(key);
  if (prior) { re += prior.re; im += prior.im; }
  if (re === 0 && im === 0) ket.delete(key);
  else ket.set(key, {word, re, im});
}
function move(word, edge, term) {
  const next = [...word];
  next[edge] = term.left;
  next[edge + 1] = term.right;
  next[4 + edge] += term.changeThirds;
  assert.equal(term.changeThirds, kernel.electric_charge_thirds(term.left) -
    kernel.electric_charge_thirds(word[edge]));
  assert.equal(term.changeThirds, kernel.electric_charge_thirds(word[edge + 1]) -
    kernel.electric_charge_thirds(term.right));
  return next;
}
function step(input, [gate, edge]) {
  const output = new Map();
  for (const {word, re, im} of input.values()) {
    const terms = materialTerms(kernel, 'exchange', word[edge], word[edge + 1]);
    assert.equal(terms.length, 1);
    assert.equal(terms[0].amplitudeHalves, 2);
    const swapped = move(word, edge, terms[0]);
    if (gate === 'exchange') {
      add(output, swapped, re, im);
    } else {
      // H=(I+S)/2 + i(I-S)/2; H† reverses the signed exposure.
      assert.ok(gate === 'half' || gate === 'adjoint');
      const sign = gate === 'half' ? 1 : -1;
      add(output, word, (re-sign*im)/2, (im+sign*re)/2);
      add(output, swapped, (re+sign*im)/2, (im-sign*re)/2);
    }
  }
  assert.equal(norm(output), norm(input));
  return output;
}
function route(ket, gates) {
  return gates.reduce(step, ket);
}
const adjoints = {exchange: 'exchange', half: 'adjoint', adjoint: 'half'};
const inverse = word => [...word].reverse().map(([gate, edge]) => [adjoints[gate], edge]);
const transfer = protocol.outer_bond_transfer.map(edge => ['exchange', edge]);
function compile(word) {
  // Bring the other pair to the identical physical contact, use it, then restore
  // the sites. On this contact H† = SH, so both signs use one pulse setting.
  return word.flatMap(([gate, edge]) => {
    if (gate === 'exchange') return [[gate, edge]];
    assert.ok(edge === 0 || edge === 2);
    const pulse = [['half', 0]];
    if (gate === 'adjoint') pulse.push(['exchange', 0]);
    return edge === 0 ? pulse : [...transfer, ...pulse, ...inverse(transfer)];
  });
}
const gates = compile(protocol.route);
const undo = compile(inverse(protocol.route));

function resolveRecord(ket, readLabel) {
  const outcomes = new Map();
  for (const item of ket.values()) {
    const label = readLabel(item.word);
    if (!outcomes.has(label)) outcomes.set(label, new Map());
    add(outcomes.get(label), item.word, item.re, item.im);
  }
  return outcomes;
}
function flip(ket) {
  const result = new Map();
  for (const {word, re, im} of ket.values()) {
    const sign = word[1] === down ? -1 : 1;
    add(result, word, sign*re, sign*im);
  }
  return result;
}
function prepare(left, right) {
  const initial = [up, left, right, up, 0, 0, 0];
  const collars = new Map();
  for (const term of materialTerms(kernel, 'repair', left, right)) {
    const key = [term.coin, term.collar].join(',');
    if (!collars.has(key)) collars.set(key, new Map());
    add(collars.get(key), move(initial, 1, term), term.amplitudeHalves/2, 0);
  }
  assert.equal(collars.size, 2);
  for (const ket of collars.values()) assert.equal(norm(ket), 0.5);
  return collars;
}
function specimens(ket, label) {
  if (label === 'birth') return [ket];
  if (label === 'reversed') return [flip(ket)];
  const orders = resolveRecord(ket, word => word[2] === down);
  assert.equal(orders.size, 2);
  return label === 'resolved_order' ? [orders.get(true)] : [...orders.values()];
}
function observe(ket, left, firstMeter, between) {
  const raw = route(ket, gates);
  const fluxAtA = word => word[5];
  const firstGroups = resolveRecord(raw, word => firstMeter === 'seam' ?
    fluxAtA(word) : word.slice(0,4).indexOf(down));
  const output = [0,0,0,0];
  // Calibration follows from the known opening and which side of the cut holds
  // the one charge. The other endpoint reads the opposite electrical orientation.
  const oddFlux = -kernel.electric_charge_thirds(left);
  const signIndex = value => {
    assert.ok(value === oddFlux || value === oddFlux - 3);
    return value === oddFlux ? 0 : 1;
  };
  for (const group of firstGroups.values()) {
    const fluxes = new Set([...group.values()].map(({word}) => fluxAtA(word)));
    assert.equal(fluxes.size, 1);
    const first = signIndex([...fluxes][0]);
    const returned = route(group, undo);
    const strands = between === 'erase_order' ?
      [...resolveRecord(returned, word => word[1] === down).values()] :
      [between === 'reverse' ? flip(returned) : returned];
    for (const strand of strands) {
      for (const [value, branch] of resolveRecord(route(strand, gates), fluxAtA))
        output[2*first + signIndex(value)] += norm(branch);
    }
  }
  assert.equal(output.reduce((a,b) => a+b), norm(ket));
  return output;
}
function run(left, right) {
  const collars = prepare(left, right);
  // Compare operation on each complete tree word, including reference sites
  // and flux, so equality also holds on every superposition of the four words.
  const example = [...[...collars.values()][0].values()][0].word;
  const orbit = new Map([[example.join(','), example]]);
  for (const word of orbit.values()) {
    for (const edge of [0,1,2]) {
      const [term] = materialTerms(kernel, 'exchange', word[edge], word[edge+1]);
      const next = move(word, edge, term);
      orbit.set(next.join(','), next);
    }
  }
  assert.equal(orbit.size, 4);
  for (const word of orbit.values()) {
    const basis = new Map();
    add(basis, word, 1, 0);
    const compact = route(basis, protocol.route);
    assert.deepEqual(route(basis, gates), compact);
    assert.deepEqual(route(compact, undo), basis);
  }
  const arms = {};
  for (const prep of ['birth','reversed','resolved_order','dephased']) {
    arms[prep] = {};
    for (const first of ['seam','resolved_stock']) {
      arms[prep][first] = {};
      for (const between of protocol.between) {
        const banks = [...collars.values()].map(ket => {
          const source = specimens(ket, prep);
          const probability = source.reduce((total, strand) => total + norm(strand), 0);
          const table = [0,0,0,0];
          for (const strand of source) {
            const values = observe(strand, left, first, between);
            values.forEach((value,i) => { table[i] += value / probability; });
          }
          return table;
        });
        assert.deepEqual(banks[0], banks[1]);
        arms[prep][first][between] = banks[0];
      }
    }
  }
  return arms;
}

// One terminal read by the independent mixed-axis apparatus. The outer charge
// flag has a single accepting value. On that support the released effects are
// (I+s*t*S)/4 for the two individual signs. Keep flag failures in the law.
function terminalSigns(ket) {
  const at = new Map();
  let outside = 0;
  for (const {word,re,im} of ket.values()) {
    if (word[0] === up && word[3] === up) {
      const site = word[1] === down ? 1 : 2;
      assert.ok(!at.has(site));
      at.set(site, [re,im]);
    } else {
      outside += re*re + im*im;
    }
  }
  const [a,b] = at.get(1) ?? [0,0];
  const [c,d] = at.get(2) ?? [0,0];
  const values = [1,-1,-1,1].map(sign => ((a+sign*c)**2 + (b+sign*d)**2)/4);
  values.push(outside);
  assert.equal(values.reduce((x,y) => x+y), norm(ket));
  return values;
}

function pick(weights, seed) {
  const total = weights.reduce((a,b) => a+b);
  let position = createHash('sha256').update(seed).digest().readUInt32BE() * total / 2**32;
  for (const [i, weight] of weights.entries()) {
    if (position < weight) return i;
    position -= weight;
  }
  throw new Error('Empty sampling distribution');
}
function heldReader() {
  const design = protocol.held_bank;
  const source = JSON.parse(read('native-readout.json'));
  assert.equal(source.original_archive.level8.manifest_sha256, design.manifest_sha256);
  const calibration = source.exact_and_table;
  assert.deepEqual([calibration.chart, calibration.trial, calibration.active_axis,
    calibration.held_axis, calibration.exact_intact_correlation], [26,'idle (0)','Z','X',-1]);
  assert.equal(calibration.release_table_intact_correlation, -0.9999999999999992);
  assert.equal(calibration.equal_ballots_out_of_2_to_53_on_intact, 4);
  const independent = calibration.conditional_router_then_terminal_forecast;
  assert.deepEqual(independent.site_order_CABD, design.owners_C_A_B_D);
  const signPairs = independent.second_outcomes_in_order;
  assert.deepEqual(signPairs, ['++','+-','-+','--','outside_original_pair']);
  const banks = {};
  for (const [meter, fine] of [['coarse_link_only', false], ['fine_charge_location', true]]) {
    const groupsByCoin = [...prepare(0,6).values()].map(ket => {
      const selected = resolveRecord(ket, word => word[1] === down).get(true);
      const routed = route(selected, gates);
      const groups = resolveRecord(routed, word => fine ? word.slice(0,4).indexOf(down) : word[5]);
      return [...groups.entries()].sort(([a],[b]) => a-b).map(([label, group]) => {
        const {word} = group.values().next().value;
        const outcome = {flux: word[5], owner: fine ? design.owners_C_A_B_D[label] : null};
        const exact = terminalSigns(flip(route(group, undo))).map(p => p/norm(selected));
        const ref = independent.rows[meter].find(r => r.first_middle_flux_at_A_thirds === outcome.flux &&
          (!fine || r.first_charge_owner === outcome.owner));
        assert.ok(ref, 'No independent branch with these first records');
        const rational = s => {
          const [n,d] = String(s).split('/').map(Number);
          return n/(d ?? 1);
        };
        assert.deepEqual(exact, ref.later_joint_probabilities.phase_reversal_at_A.map(rational));
        return {...outcome, exact};
      });
    });
    assert.deepEqual(groupsByCoin[0], groupsByCoin[1]);
    const groups = groupsByCoin[0];
    const firstWeights = groups.map(g => g.exact.reduce((a,b) => a+b));
    assert.equal(firstWeights.reduce((a,b) => a+b), 1);
    const counts = groups.map(() => Array(5).fill(0));
    const digest = createHash('sha256');
    const examples = [];
    for (let trial = 0; trial < design.trials_per_meter; trial++) {
      const seed = [design.seed,meter,trial].join('/');
      const i = pick(firstWeights, seed + '/first');
      const j = pick(groups[i].exact, seed + '/second');
      counts[i][j]++;
      const {flux, owner} = groups[i];
      const record = [trial, flux, 0-flux, owner, signPairs[j]];
      digest.update(JSON.stringify(record) + '\n');
      if (trial < 4) examples.push(record);
    }
    banks[meter] = {groups, counts, example_records: examples, records_sha256: digest.digest('hex')};
  }
  return {second_outcomes: signPairs, trials_per_meter: design.trials_per_meter, banks};
}
const receipt = {
  protocol_sha256: sha(protocolBytes), archive_gateways: links, joint_order: protocol.joint_order,
  one_contact_route: gates, one_contact_return: undo,
  arms: {double_left: run(6,0), double_right: run(0,6)},
  held_terminal: heldReader(),
};
if (args.verify) {
  assert.deepEqual(JSON.parse(read('receipt.json')), receipt);
  console.log('Verified complete sequential Born laws for both birth orientations and both collars.');
} else {
  console.log(JSON.stringify(receipt, null, 2));
}
