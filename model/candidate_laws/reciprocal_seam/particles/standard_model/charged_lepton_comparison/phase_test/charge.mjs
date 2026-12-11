// Transport one charged birth product on two interleaved sets of three receivers.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const archive = JSON.parse(readFileSync(process.argv[2], "utf8")).archive;
const root = resolve(process.argv[3], "docs/LSS");
const bytes = readFileSync(resolve(root,"engine/lss.wasm"));
const digest = value => createHash("sha256").update(value).digest("hex");
const kernelHash = digest(bytes);
assert.ok(["2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916",
           "a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0"].includes(kernelHash));
const reader = resolve(root,"electric-field.js");
assert.equal(digest(readFileSync(reader)),"6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const {ElectricField, rational, showFraction} = await import(pathToFileURL(reader));
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const t = archive.marked_turn;
const oriented = [...t.rim.slice(t.birth_edge), ...t.rim.slice(0,t.birth_edge)];
const sites = [...oriented.map(e=>BigInt(e.owners[0])), BigInt(t.parking_gateway.owners[1])];
const rim = sites.slice(0,6);
const links = [...rim.map((a,i)=>[a,rim[(i+1)%6]]), [sites[1],sites[6]]];
assert.deepEqual(oriented.map(e=>e.owners), links.slice(0,6).map(e=>e.map(Number)));
const q = s=>kernel.electric_charge_thirds(s);
const inventory = s=>(s===6 ? 2 : Number(s===4 || s===5));

function trial(branch, moving) {
    const initial = new Map(sites.map(a=>[a,0]));
    t.precursor_loads.forEach((load,i)=>initial.set(sites[i],load===2 ? 6 : 0));
    const stocks = new Map(initial);
    const field = new ElectricField(links);
    function book(what,i,j,outcome=0) {
        const a=sites[i], b=sites[j];
        const r=field.compare(kernel,what,stocks,a,b,outcome);
        assert.deepEqual(r.peer,rational(-r.outward.n,r.outward.d));
        if (what==="repair" && r.term.coin!==null) assert.equal(Math.abs(r.term.amplitudeHalves),1);
        else assert.equal(r.term.amplitudeHalves,2);
        for(const site of sites)
            assert.deepEqual(field.enclosed([site]),rational(q(stocks.get(site))-q(initial.get(site))));
        assert.equal(Array.from(stocks.values(),inventory).reduce((u,v)=>u+v,0),2);
    }
    book("repair",0,1,branch);
    if(stocks.get(sites[0])!==moving) book("exchange",0,1);
    book("exchange",1,6);
    const snapshot=()=>JSON.stringify([sites.map(a=>stocks.get(a)),links.map(([a,b])=>showFraction(field.read(a,b)))]);
    function run(word) { for (const e of word) book("exchange",e,e+1); }
    // Conjugate one local swap with the trips to it. All intervening stocks return.
    function swap(lo,hi) {
        const forward=Array.from({length:hi-lo},(_,n)=>lo+n);
        return [...forward,...forward.slice(0,-1).reverse()];
    }
    // The right transposition acts first. The complete cycle is 0 -> 2 -> 4 -> 0.
    const cycle=start=>[...swap(start+2,start+4),...swap(start,start+2)];
    const d=[0,2,4];
    const owner=()=>rim.findIndex(a=>stocks.get(a)===moving);
    const records=[];
    for(let launch=0;launch<3;launch++) {
        const prepare=Array.from({length:2*launch},(_,n)=>n);
        run(prepare);
        const baseline=snapshot();
        const route=[];
        for(let k=0;k<3;k++){run(cycle(0));route.push(owner());}
        assert.deepEqual(route, [1,2,0].map(k=>2*((launch+k)%3)));
        assert.equal(snapshot(),baseline);
        // Same matter and flux at the receiver with separately compiled circuits.
        run(cycle(0));run(d);
        const first=snapshot();
        run(d.toReversed());run(cycle(0).toReversed());
        assert.equal(snapshot(),baseline);
        run(d);run(cycle(1));
        assert.equal(snapshot(),first);
        assert.equal(owner(),2*((launch+1)%3)+1);
        run(cycle(1).toReversed());run(d.toReversed());
        // Quiet primary services on these same seven owners.
        for (let i=0;i<6;i++) book("repair",i,(i+1)%6);
        book("repair",1,6);
        assert.equal(snapshot(),baseline);
        // A winding uses the closing seam. It must be visible for a charged stock.
        const eb=links.slice(0,6).map(([a,b])=>field.read(a,b).n);
        for(let k=0;k<6;k++){const i=(2*launch+k)%6;book("exchange",i,(i+1)%6);}
        const wind=links.slice(0,6).map(([a,b],i)=>Number(field.read(a,b).n-eb[i]));
        assert.ok(wind.every(change=>change+q(moving)===0));
        for(let k=5;k>=0;k--){const i=(2*launch+k)%6;book("exchange",(i+1)%6,i);}
        assert.equal(snapshot(),baseline);
        // Check each addressed transposition on the full charged word.
        const exchangeOutputs=[];
        for (const [a,b] of [[0,2],[2,4],[0,4]]) {
            run(swap(a,b));
            exchangeOutputs.push(owner()/2);
            run(swap(a,b).toReversed());
            assert.equal(snapshot(),baseline);
        }
        records.push({launch:2*launch,arrivals:route,received:2*((launch+1)%3)+1,
                      unchanged_quiet:true,turn_restored:true,translated_cycle_agrees:true,
                      transposition_outputs:exchangeOutputs,geometric_winding:wind});
        run(prepare.toReversed());
    }
    return records;
}

const replay={};
for(const [stock,label] of [[5,"charged"],[4,"neutral"]]) {
    const trials=Array.from({length:4},(_,n)=>trial(n,stock));
    for(const row of trials) assert.deepEqual(row,trials[0]);
    replay[label]=trials[0];
}
// A separate intact-pair experiment keeps the native weak orders coherent.
// Use sharp calibration copies here to certify each relative amplitude and
// its transported material and field words. No feedback selects the moving sibling.
const pair=[];
for(let branch=0;branch<4;branch++) {
    const stock=new Map(sites.map(a=>[a,0]));
    t.precursor_loads.forEach((load,i)=>stock.set(sites[i],load===2 ? 6 : 0));
    const field=new ElectricField(links);
    const book=(op,i,j,k=0)=>field.compare(kernel,op,stock,sites[i],sites[j],k);
    const birth=book("repair",0,1,branch).term;
    book("exchange",1,6);
    const mover=stock.get(sites[0]);
    assert.equal(q(mover)+q(stock.get(sites[6])),-3);
    const before=links.map(([a,b])=>field.read(a,b).n);
    for(let i=0;i<6;i++) assert.equal(book("exchange",i,(i+1)%6).term.amplitudeHalves,2);
    const wind=links.map(([a,b],i)=>Number(field.read(a,b).n-before[i]));
    assert.equal(stock.get(sites[0]),mover);
    assert.ok(wind.slice(0,6).every(e=>e+q(mover)===0));
    assert.equal(wind[6],0);
    pair.push({coin:birth.coin,amplitude_halves:birth.amplitudeHalves,moving_charge:q(mover),
               parked_charge:q(stock.get(sites[6])),electric_winding:wind.slice(0,6)});
}
// Sharp field steps on one isolated enrolled hexagon. Start with the six recorded
// increments or their extremal alternating control. No lepton value enters the beam line.
function isolated(input) {
    const graph = new ElectricField(links.slice(0,6),[rim],rim.map((a,i)=>[a,rim[(i+1)%6],rational(input[i])]));
    const flux=()=>showFraction(graph.faces.values().next().value.magnetic);
    const readings=[flux()];
    for(let j=0;j<3;j++){graph.step();readings.push(flux());}
    for(let j=0;j<3;j++)graph.step(rational(1,3),true);
    assert.deepEqual(rim.map((a,i)=>graph.read(a,rim[(i+1)%6])),input.map(x=>rational(x)));
    assert.equal(flux(),"0");
    return readings;
}
// At the second update only the initial curl and area of each adjacent face enter.
// Give the public area-weighted field solver an aperture preserving those sums.
const checked=[];
if(process.argv[4]) {
    const module=resolve(root,"sphere-field.js");
    assert.equal(digest(readFileSync(module)),"f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e");
    const {SphereField}=await import(pathToFileURL(module));
    const survey=JSON.parse(readFileSync(process.argv[4],"utf8"));
    assert.equal(survey.manifest_sha256,archive.manifest_sha256);
    for(const row of survey.measurements.filter(r=>r.neighbours)) {
        const left=[],right=[],corners=[6],E=[];
        for(const [index,[multiplicity,cornerCount,curl]] of row.neighbours.entries()) {
            const j=index+1;
            corners.push(cornerCount);
            const contribution=index===0 ? row.primary_circulation_thirds : 0;
            for(let k=0;k<multiplicity;k++) {
                left.push(0);right.push(j);E.push(rational(k===0 ? contribution : 0));
            }
            left.push(j);right.push(-1);E.push(rational(curl+contribution));
        }
        const field=new SphereField({left,right,corners,faces:corners.length}).load(E);
        assert.deepEqual(field.circulation(0),rational(row.primary_circulation_thirds));
        row.neighbours.forEach((n,i)=>assert.deepEqual(field.circulation(i+1),rational(n[2])));
        const start=field.clone();
        field.step();assert.equal(showFraction(field.flux(0)),row.flux[1]);
        field.step();assert.equal(showFraction(field.flux(0)),row.flux[2]);
        checked.push({face_id:row.face_id,second_flux:row.flux[2]});
        field.step(rational(1,3),true);field.step(rational(1,3),true);
        assert.ok(field.equals(start));
    }
}
console.log(JSON.stringify({kernel_sha256:kernelHash,manifest_sha256:archive.manifest_sha256,face:t.face_id,
    holder_offsets:rim.map(Number),parked_sibling:Number(sites[6]),archived_lower_receiver:t.archived_lower_receiver,
    replay,intact_pair:pair,area_weighted_crosschecks:checked,isolated:{named:isolated(oriented.map(e=>e.primary_thirds[0])),
    positive_extreme:isolated([3,0,3,0,3,0]),negative_extreme:isolated([-3,0,-3,0,-3,0]),
    blank:isolated([0,0,0,0,0,0])}}));
