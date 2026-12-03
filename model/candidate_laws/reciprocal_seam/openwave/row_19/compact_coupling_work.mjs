// Signed work and independent clock readouts for the two indexed Level 13 partner heralds.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';

import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';

const checkout = process.env.OPH_HISTORICAL_LDC_CHECKOUT;
if (!checkout) throw new Error('Set OPH_HISTORICAL_LDC_CHECKOUT to the archived checkout for this commissioned comparison.');
const collider = pathToFileURL(resolve(checkout, 'docs/LSS') + '/');
const [packet, projectors, wasm] = await Promise.all([
    readFile(new URL('level13-collider.json', import.meta.url)),
    readFile(new URL('data/compact-exchange-audit.json', collider)),
    readFile(new URL('engine/material-wave.wasm', collider))
]);
const inputs = JSON.parse(packet);
const digest = data => createHash('sha256').update(data).digest('hex');
assert.equal(digest(wasm), inputs.collider_calibrations_sha256[2]);
assert.equal(digest(projectors), inputs.collider_calibrations_sha256[1]);
const api = (await WebAssembly.instantiate(wasm)).instance.exports;
const shots = 65536;
const round = n => Number(n.toFixed(9));
const near = (x, y, e = 2e-10) => assert(Math.abs(x-y) <= e, `Disagreement: ${x}, ${y}`);

function hits(probability, key) {
    assert(probability >= -1e-10 && probability <= 1+1e-10);
    let s = createHash('sha256').update(key).digest().readUInt32LE(0);
    let count = 0;
    for (let i = 0; i < shots; i++) {
        // Each independent instrument and setting has its own deterministic shot stream.
        s = (s + 0x9e3779b9) >>> 0;
        let n = s;
        n = Math.imul(n ^ (n >>> 16), 0x21f0aaad);
        n = Math.imul(n ^ (n >>> 15), 0x735a2d97);
        if (((n ^ (n >>> 15)) >>> 0) / 4294967296 < probability) count++;
    }
    return count;
}

function apparatus(measurement) {
    const f = measurement.fixture;
    const n = f.cells.length * 12, partner = f.partner_index;
    const frames = JSON.parse(projectors).frames;
    const reference = frames.find(k =>
        k.mouths_by_slot.join(',') === f.cells[partner].mouths.join(','));
    const column = reference.projector_numerators.map(r => r[f.partner_internal_port]);
    const norm = Math.hypot(...column);
    column.forEach((v,i)=>near(v/norm, f.partner_compact_mode[i]));
    const raw = Array(n).fill(0);
    column.forEach((v,i)=>raw[partner*12+i] = v);
    const sourceFrame = frames.find(k=>k.mouths_by_slot.join(',')===f.cells[0].mouths.join(','));
    const otherColumn = sourceFrame.projector_numerators.map(r=>r[f.source_internal_port]);
    const remote = Array(n).fill(0);
    const remoteNorm = Math.hypot(...otherColumn);
    otherColumn.forEach((v,i)=>remote[i]=v/remoteNorm);
    const seams = [];
    for (const [i] of f.cells.entries()) {
        for (const [a,b] of f.local_edges) {
            seams.push({a:12*i+a,b:12*i+b,kind:i===partner?'internal':'other'});
        }
    }
    for (const [i,a,j,b] of f.gateways)
        seams.push({a:12*i+a,b:12*j+b,kind:i===partner || j===partner?'gateway':'other'});
    assert.equal(seams.filter(s=>s.kind==='internal').length,30);
    assert.equal(seams.filter(s=>s.kind==='gateway').length,3);
    const used = Array.from({length:n},()=>new Set()), groups=[];
    for(const [index,{a,b}] of seams.entries()){
        let k=0;
        while(used[a].has(k) || used[b].has(k)) k++;
        used[a].add(k); used[b].add(k); (groups[k]??=[]).push(index);
    }
    const eigenvalues={};
    for(const kind of ['internal','gateway','other']){
        const twice = Array(n).fill(0);
        for(const s of seams.filter(s=>s.kind===kind)){
            twice[s.a]+=raw[s.a]-raw[s.b]; twice[s.b]+=raw[s.b]-raw[s.a];
        }
        const j=raw.findIndex(v=>v!==0);
        const multiple=twice[j]/raw[j];
        assert.deepEqual(twice,raw.map(v=>multiple*v || 0));
        eigenvalues[kind]=multiple/2 || 0;
    }
    return {n,seams,groups,eigenvalues,mode:raw.map(v=>v/norm),remote,uniform:Array(n).fill(1/Math.sqrt(n))};
}

function init(g, vec, kind, gain, solo=false) {
    assert.equal(api.material_reset(g.n),1);
    for(const s of g.seams)
        assert.equal(api.material_edge(s.a,s.b,s.kind===kind ? gain : solo ? 0 : 1),1);
    vec.forEach(([re,im],i)=>{if(re || im) assert.equal(api.material_prepare(i,re,im),1);});
    assert.equal(api.material_seal(),1);
}
const complex = v => v.map(x=>[x,0]);
const components = g => Array.from({length:g.n},(_,i)=>[api.material_component(i,0),api.material_component(i,1)]);
const energy = g => g.seams.reduce((sum,_,i)=>sum+api.material_energy(i),0);

function cycle(g, kind, preparation, dwell) {
    // The finite support translates by the measured mode's energy change.
    // Its pointer step is 1/32 in exchange-generator units.
    const vector = g[preparation];
    let state = complex(vector), weight = 128, previous = 32;
    const expectedDerivative = preparation==='mode' ? g.eigenvalues[kind] : 0;
    const path = [];
    const settings = [...Array.from({length:9},(_,i)=>32-i),...Array.from({length:8},(_,i)=>25+i)];
    let total = null,maxLoss=0;
    for(const tick of settings) {
        init(g,state,kind,tick/32);
        const materialEnergy = energy(g);
        weight += (previous-tick)*expectedDerivative;
        assert(Number.isInteger(weight) && weight>=0 && weight<=256);
        if(total===null) total=materialEnergy+weight/32;
        near(materialEnergy+weight/32,total);
        for(let i=0;i<dwell;i++) assert.equal(api.material_step(.25),1);
        near(energy(g),materialEnergy);
        state=components(g);
        const re=state.reduce((s,v,i)=>s+v[0]*vector[i],0);
        const im=state.reduce((s,v,i)=>s+v[1]*vector[i],0);
        maxLoss=Math.max(maxLoss,Math.abs(1-re*re-im*im));
        path.push({setting:tick/32,exchange_energy:round(materialEnergy),support_pointer:weight});
        previous=tick;
    }
    assert(maxLoss<2e-10);
    assert.equal(path.at(-1).support_pointer,path[0].support_pointer);
    return {path,dwell_exposures_per_setting:dwell/4,
            work_on_mode_down:(path[0].support_pointer-path[8].support_pointer)/32,
            work_on_mode_up:(path[8].support_pointer-path.at(-1).support_pointer)/32,
            max_departure_from_original_ray:Number(maxLoss.toExponential(3))};
}

function independentReaders(g, vector, kind, gain, solo, key) {
    // Group the disjoint bond projectors into binary yes/no measurements.
    init(g,complex(vector),kind,gain,solo);
    const matchCounts=g.groups.map((group,i)=>{
        const p=group.reduce((s,j)=>s+api.material_energy(j),0);
        return hits(p,key+'/matching/'+i);
    });
    const seamReading=matchCounts.reduce((a,b)=>a+b,0)/shots;
    // Independently reset and use five local exposures for a phase-velocity comparison.
    init(g,complex(vector),kind,gain,solo);
    const clock=[];
    for(let cut=0;cut<=4;cut++){
        if(cut) assert.equal(api.material_step(.25),1);
        clock.push([0,1].map(k=>hits((1+api.material_overlap(k))/2,key+'/clock/'+cut+'/'+k)));
    }
    const phase=clock.map(([x,y])=>Math.atan2(2*y/shots-1,2*x/shots-1));
    const frequency=-phase.slice(1).reduce((sum,phi,i)=>{
        const d=phi-phase[i];
        return sum+Math.atan2(Math.sin(d),Math.cos(d));
    },0);
    // Union bound covers <4096 Bernoulli proportions in this entire receipt.
    const hp=Math.sqrt(Math.log(2*4096/.01)/(2*shots));
    const angleError=Math.asin(2*Math.SQRT2*hp);
    assert(6*.25+2*angleError<Math.PI);
    return {matching_counts:matchCounts,expected_energy_error:round(hp*matchCounts.length),
        seam_energy:round(seamReading),clock_xy_counts:clock,frequency:round(frequency),
        frequency_error:round(2*angleError)};
}

function run(m){
    const g=apparatus(m);
    assert.equal(g.eigenvalues.internal,3);
    assert.equal(g.eigenvalues.gateway,0);
    assert.equal(g.eigenvalues.other,0);
    const book=m.trials.find(t=>t.operation==='partner');
    assert(book.classifications[1]>0);
    const tests={};
    for(const kind of ['internal','gateway']){
        const arms={};
        for(const prep of ['mode','remote','uniform']){
            const key=m.birth.formation_rank+'/'+kind+'/'+prep;
            const derived=prep==='mode'?g.eigenvalues[kind]:0;
            // The independent generalized-force meter exposes only the chosen bond terms.
            const force=independentReaders(g,g[prep],kind,1,true,key+'/force');
            near(force.frequency,derived,force.frequency_error); near(force.seam_energy,derived,force.expected_energy_error);
            const full={};
            for(const gain of [1,.75]){
                const reading=independentReaders(g,g[prep],kind,gain,false,key+'/'+gain);
                const value=(prep==='uniform'?0:3)+(gain-1)*derived;
                near(reading.seam_energy,value,reading.expected_energy_error);
                near(reading.frequency,value,reading.frequency_error);
                full[gain]=reading;
            }
            arms[prep]={cycle:cycle(g,kind,prep,1),slower_cycle:cycle(g,kind,prep,4),
                generalized_force_readers:force,endpoint_readers:full};
        }
        tests[kind]=arms;
    }
    // An ordinary point stock at a gateway has positive susceptibility on both sets.
    const point=Array(g.n).fill(0);
    point[m.fixture.partner_index*12+m.fixture.partner_gateway]=1;
    const pointCalibration={};
    for(const [kind,prediction] of [['internal',2.5],['gateway',.5]]){
        init(g,complex(point),kind,1,true);
        const counts=g.groups.map((group,i)=>hits(group.reduce((s,j)=>s+api.material_energy(j),0),
            m.birth.formation_rank+'/point/'+kind+'/'+i));
        near(energy(g),prediction);
        const read=counts.reduce((a,b)=>a+b,0)/shots;
        const error=Math.sqrt(Math.log(2*4096/.01)/(2*shots))*g.groups.length;
        near(read,prediction,error);
        pointCalibration[kind]={matching_counts:counts,mean:round(read),simultaneous_error:round(error)};
    }
    const remoteBook=m.trials.find(t=>t.operation==='source');
    assert(remoteBook.classifications[0]>0);
    return {birth:m.birth,registered_partner_compact_classifications:book.classifications,
        registered_source_only_compact_classifications:remoteBook.classifications,
        identified_receiver:m.fixture.cells[m.fixture.partner_index].offset,eigenvalues:g.eigenvalues,
        controls:pointCalibration,arms:tests};
}
const output={level13_collider_receipt_sha256:digest(packet),projectors_sha256:digest(projectors),
    wasm_sha256:digest(wasm),shots_per_readout:shots,results:inputs.measurements.map(run),
    scope:'Fresh conditional partner modes and equal-stock uniform controls. Controller settings are dimensionless multipliers of the LDC exchange Hamiltonian. Its finite support pointer is a supplied reversible ledger. Neither a proper-volume strain nor an independent physical-gravity coupling is measured.'};
if(process.argv.includes('--verify')){
    assert.deepEqual(output,JSON.parse(await readFile(new URL('compact-coupling-work.json',import.meta.url))));
    console.log('Verified signed work cycles, compact occupancy, phase, seam energy and gateway calibration on both indexed births.');
}else console.log(JSON.stringify(output,null,2));
