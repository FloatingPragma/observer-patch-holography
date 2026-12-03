// Rebook the collider's existing preparations on the two measured Level 13 births.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';

import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';

const checkout = process.env.OPH_HISTORICAL_LDC_CHECKOUT;
if (!checkout) throw new Error('Set OPH_HISTORICAL_LDC_CHECKOUT to the archived checkout for this commissioned comparison.');
const site = pathToFileURL(resolve(checkout, 'docs/LSS') + '/');
const data = new URL('data/', site);
const {findIndexedFormation} = await import(new URL('campaign-index-core.js', site));
const {catalogueCell} = await import(new URL('compact-source.js', site));
const {heraldTrial} = await import(new URL('birth-herald.js', site));
const {compactTrial} = await import(new URL('compact-exchange.js', site));
const digest = bytes => createHash('sha256').update(bytes).digest('hex');
globalThis.fetch = async request => {
    const url = new URL(request);
    assert.equal(url.protocol, 'file:');
    return new Response(await readFile(url));
};
const [geometry, projectors, kernel, source] = await Promise.all([
    readFile(new URL('compact-cells.json', data)),
    readFile(new URL('compact-exchange-audit.json', data)),
    readFile(new URL('engine/material-wave.wasm', site)),
    readFile(new URL('../../thermal_probes/material/level13-source.json', import.meta.url))
]);
const sourceRecord = JSON.parse(source);
const geometryPacket = JSON.parse(geometry);
const api = (await WebAssembly.instantiate(kernel)).instance.exports;
const measurements = [];
const entropyPanels = [];
const entropyMode = process.argv.includes('--entropy');
for (const [i, rank] of [8, 10].entries()) {
    const a = sourceRecord.source_sites[2 * i], b = sourceRecord.meter_sites[i];
    const indexed = await findIndexedFormation('l13', {a,b,rank}, new URL('archive-index/', data));
    assert(indexed, 'The independently indexed formation is missing');
    const component = indexed.shape_class ? indexed.record : null;
    const station = component === null ? indexed.supplemental_stations[0] : null;
    const fixture = await catalogueCell(geometryPacket, {board:'l13', component, station,
        source:indexed.source, radius:5}, data);
    const birth = fixture.formation;
    assert.equal(birth.formation_rank, rank);
    assert.deepEqual([birth.source_offset,birth.partner_offset].sort((x,y)=>x-y), [a,b].sort((x,y)=>x-y));
    fixture.campaign_key = ['catalogue',component === null ? 'station' : 'footprint',
        fixture.id,indexed.source,'r'+fixture.completed_radius].join('-');
    if (entropyMode) {
        const preparations = [];
        for (const prep of ['birth-singlet','birth-symmetric','birth-marked','compact-a','phase-flat']) {
            const cfg = {id:['matched-entropy',indexed.source,rank,prep].join('-'),
                board:'l13',radius:5,pattern:'open',t:1,prep};
            const {reading,idealEnergy} = compactTrial(cfg,fixture,geometryPacket,api);
            preparations.push({prep,idealEnergy:Number(idealEnergy.toFixed(9)),reading});
        }
        assert.deepEqual(preparations[0].reading.initial_both_mouth_hits, preparations[1].reading.initial_both_mouth_hits);
        assert.deepEqual(preparations[3].reading.initial_home_port_hits, preparations[4].reading.initial_home_port_hits);
        // Deterministic first-cut histogram uses the LDC's common random numbers.
        // An independent signed-source projector and later energy readings separate the states.
        entropyPanels.push({birth,preparations});
        continue;
    }
    const trials = [];
    for (const operation of ['none','source','partner','both']) {
        const run = heraldTrial(fixture, geometryPacket, JSON.parse(projectors), api, operation, true);
        const end = run.journal.at(-1);
        trials.push({operation,ports:run.ports,classifications:run.classification_cohort,
            terminal_positions:end.position,terminal_exchange_exposure:end.time,
            branch_readings:run.branch_readings,shot_ledger_sha256:digest(JSON.stringify(run))});
    }
    const nativeArms = Object.fromEntries(Object.entries(sourceRecord.arms).map(([word,arm])=>{
        const delta = arm.changed_contacts.find(e=>e.sites.includes(a) && e.sites.includes(b));
        return [word,delta ? delta.arm[2]===1 : true];
    }));
    for (const [word,forms] of Object.entries(nativeArms)) assert.equal(forms, word[i]==='1');
    measurements.push({birth,completed_radius:fixture.completed_radius,
        native_formation_by_four_source_word:nativeArms,trials,fixture:{
        cells:fixture.cells.map(({offset,ring,mouths})=>({offset,ring,mouths})),
        local_edges:geometryPacket.internal,gateways:fixture.gateways,
        source_gateway:fixture.source.gateway,partner_gateway:fixture.partner.gateway,
        source_internal_port:fixture.source.adjacent_sensitive_port,
        partner_internal_port:fixture.partner.adjacent_sensitive_port,partner_index:fixture.partner_cell,
        partner_compact_mode:fixture.partner.modes[0]}});
}
const receipt = entropyMode ? {source_sha256:digest(source),panels:entropyPanels,
    scope:'Phase-related pure preparations on matched ports at preparation. Every port-region reduced spectrum then agrees within a phase-related pair. Recorded energy is on the independent homogeneous exchange apparatus.'} : {level:13,native_seed:sourceRecord.seed,source_sha256:digest(source),
    collider_calibrations_sha256:[geometry,projectors,kernel].map(digest),
    scope:'Fresh equal-load weak-upper preparations of the two recorded singlets. Swaps and compact projectors are collider interventions. Conditional clock and exchange-energy readers use independent replicas.',
    measurements};
if (process.argv.includes('--verify')) {
    const name = entropyMode ? 'level13-collider-entropy.json' : 'level13-collider.json';
    assert.deepEqual(receipt,JSON.parse(await readFile(new URL(name,import.meta.url))));
    console.log('Verified '+name+' on both indexed Level 13 births.');
} else {
    console.log(JSON.stringify(receipt,null,2));
}
