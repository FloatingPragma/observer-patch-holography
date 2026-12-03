import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {mkdtemp, readFile, rm, writeFile} from 'node:fs/promises';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {DatabaseSync} from 'node:sqlite';
import {gunzipSync} from 'node:zlib';

import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';

const checkout = process.env.OPH_HISTORICAL_LDC_CHECKOUT;
if (!checkout) throw new Error('Set OPH_HISTORICAL_LDC_CHECKOUT to the archived checkout for this commissioned comparison.');
const root = pathToFileURL(resolve(checkout, 'docs/LSS') + '/');
const component = 4293383343;
const board = 'l202';
const sha = bytes => createHash('sha256').update(bytes).digest('hex');

async function pinned(path, digest) {
  const bytes = await readFile(new URL(path, root));
  assert.equal(sha(bytes), digest, path);
  return bytes;
}

const [geometry, wasm, energies, kicks, shard] = await Promise.all([
  pinned('data/compact-cells.json', '5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413'),
  pinned('engine/material-wave.wasm', 'b8c0194fa0318be4c373d70b116053d1f71bab0c5eabc65ca867e342145cc3d6'),
  pinned('data/birth-receipts.bin', '73f592343587d891af0daab471de84b997f1f4ace9dc23ac597f2140f5bb6a38'),
  pinned('data/birth-recoil.bin', '297a8476f673b6a8ebe40b82c89105f1d38955eeb80eb5a794b476d9a12835e5'),
  pinned('data/catalogue/l202-4-bbb185a7f505f5f8.gz', '6493ecaf674b333484f2297507205db45abbaab2e0c63dafc62f0041d96b2daf'),
]);
const packet = JSON.parse(geometry);
const fixture = packet.cases.find(c => c.board === board && c.id === component);
const database = gunzipSync(shard);
assert.equal(fixture.archive_sha256, sha(database));
const {source_offset, partner_offset, receiver_offset, formation_rank} = fixture.formation;
assert.equal(fixture.cells[0].offset, source_offset);
assert.equal(fixture.cells[fixture.partner_cell].offset, partner_offset);
assert(fixture.gateways.some(([a,p,b,q]) => a === 0 && p === fixture.source.gateway
  && b === fixture.partner_cell && q === fixture.partner.gateway));

async function catalogueRecords() {
  const temporary = await mkdtemp(join(tmpdir(), 'oph-pair-'));
  try {
    const file = join(temporary, 'catalogue.db');
    await writeFile(file, database);
    const db = new DatabaseSync(file, {readOnly:true});
    try {
      const footprint = db.prepare(`SELECT shape,edges,positive_marked_seams,site_work_gaps,
        bond_work_half_gaps FROM footprints WHERE board = ? AND component_id = ?`).get(board, component);
      const seams = db.prepare(`SELECT first_offset,second_offset,formation_rank,bond_work_half_gaps
        FROM seams WHERE board = ? AND component_id = ? ORDER BY first_offset,second_offset`).all(board, component);
      const delivery = db.prepare(`SELECT source_offset,partner_offset,receiver_offset,chart,trial,
        incoming_byte FROM deliveries WHERE board = ? AND component_id = ? AND source_offset = ?
        AND partner_offset = ? AND receiver_offset = ?`).all(board, component,source_offset,partner_offset,receiver_offset);
      const formed = seams.find(s => s.first_offset === source_offset && s.second_offset === partner_offset);
      assert.equal(formed.formation_rank, formation_rank);
      assert.equal(formed.bond_work_half_gaps, fixture.formation.bond_work_half_gaps);
      assert.equal(seams.length, footprint.edges);
      assert.equal(seams.reduce((sum,s) => sum + s.bond_work_half_gaps,0), footprint.bond_work_half_gaps);
      assert.equal(footprint.site_work_gaps, seams.length);
      assert.equal(delivery.length, 1);
      return {footprint, seams, selected_formation:fixture.formation, delivery:delivery[0]};
    } finally {
      db.close();
    }
  } finally {
    await rm(temporary, {recursive:true, force:true});
  }
}

const {birthMenu, compactTrial} = await import(new URL('compact-exchange.js', root));
const {recoilMenu, runBirthKick} = await import(new URL('birth-recoil.js', root));
const api = (await WebAssembly.instantiate(wasm)).instance.exports;
const energyMenu = birthMenu(packet);
const kickMenu = recoilMenu(packet);
function registered(id, menu, ledger, run) {
  const index = menu.findIndex(c => c.id === id);
  assert(index >= 0, id);
  assert.equal(ledger.length, 32*menu.length);
  const result = run(menu[index], fixture, packet, api);
  const digest = sha(JSON.stringify(result.reading));
  assert.equal(digest, ledger.subarray(32*index, 32*(index+1)).toString('hex'), id);
  return {result, digest};
}

const survey = await catalogueRecords();
const energy = [];
const recoil = [];
for (const prep of ['singlet','marked','symmetric']) {
  for (const [radius, gate] of [[3,'open'],[5,'open'],[5,'external-cut']]) {
    const id = [board,component,'birth',radius,gate,'birth',prep,4].join('-');
    const {result, digest} = registered(id, energyMenu, energies, compactTrial);
    const r = result.reading;
    const predicted = gate === 'external-cut' ? 2.5 : {singlet:3.5, marked:3, symmetric:2.5}[prep];
    assert(Math.abs(result.idealEnergy - predicted) < 1e-9);
    assert(r.energy_interval[0] <= predicted && predicted <= r.energy_interval[1]);
    energy.push({id,digest,prep,gate,radius,stations:r.stations,exposures:4,
      shots:r.shots,initial_mouth_hits:r.initial_both_mouth_hits,
      singlet_clicks:r.forming_singlet_clicks,matching_counts:r.matched_energy_counts,
      exchange_gaps:r.energy,interval:r.energy_interval,finite_prediction:predicted});
  }
  const id = [board,component,'birth-kick',prep,'open',0.4,0.25].join('-');
  const {result, digest} = registered(id, kickMenu, kicks, runBirthKick);
  assert.equal(result.graph.cells.length, energy.find(e => e.prep === prep && e.radius === 3).stations);
  recoil.push({id,digest,prep,radius:3,dwell:0.25,...result.reading});
}
for (const e of energy) {
  const matched = energy.filter(x => x.radius === e.radius && x.gate === e.gate);
  for (const comparison of matched) assert.deepEqual(comparison.initial_mouth_hits, e.initial_mouth_hits);
}
// For the three named zero-phase preparations, E = 2.5 + p and ΔJ = (1−2p)sin(k),
// with p the singlet-projector click probability. Predict both readings from a third register.
const comparison = recoil.map(kick => {
  const e = energy.find(value => value.prep === kick.prep && value.radius === 3);
  const p = e.singlet_clicks/e.shots;
  const error = Math.sqrt(Math.log(2*3/0.01)/(2*e.shots));
  const lower = Math.max(0, p-error);
  const upper = Math.min(1, p+error);
  const energyInterval = [2.5+lower, 2.5+upper];
  const currentInterval = [(1-2*upper)*Math.sin(0.4), (1-2*lower)*Math.sin(0.4)];
  const overlap = (a,b) => Math.max(a[0],b[0]) <= Math.min(a[1],b[1]);
  assert(overlap(energyInterval, e.interval));
  assert(overlap(currentInterval, kick.current_difference_interval));
  return {prep:kick.prep, source_singlet_click_fraction:p, singlet_fraction_interval:[lower,upper],
    predicted_exchange_gap_interval:energyInterval, predicted_current_interval:currentInterval};
});
const output = JSON.stringify({board,component,catalogue_database_sha256:sha(database),
  site_gap_per_strict_formation:1,source_port:fixture.source.gateway,partner_port:fixture.partner.gateway,
  original_catalogue:survey,material_exchange_energy:energy,opposed_phase_kicks:recoil,local_singlet_test:comparison},null,2)+'\n';
if (process.argv[2] === '--verify') {
  assert.equal(output, await readFile(new URL('work-and-exchange.json', import.meta.url),'utf8'));
  console.log('Verified three archived formation payouts and twelve commissioned pair readings.');
} else {
  assert.equal(process.argv.length, 2, 'Use --verify or redirect stdout to the result file.');
  process.stdout.write(output);
}
