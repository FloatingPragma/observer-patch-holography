// Test the strict pairs, endpoint swaps and every restored flux on the same LDC aperture.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";
const layout = JSON.parse(readFileSync(0,"utf8"));
const {edges, opening, physical, offsets, distal, sites, reference_paths: paths, transfers,
       reference_owners: refs, upper_triples: triples, transpositions, appointments, source} = layout;
const reader = resolve(process.argv[2],"docs/LSS/electric-field.js");
const wasm = readFileSync(resolve(process.argv[2],"docs/LSS/engine/lss.wasm"));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField,rational,materialTerms} = await import(pathToFileURL(reader).href);
const digest = data => createHash("sha256").update(data).digest("hex");
const charge = label => kernel.electric_charge_thirds(label);
const key = (a,b)=>[Math.min(a,b),Math.max(a,b)].join(",");
const active = new Set(physical.map(e=>key(...e)));
const steps = path => path.slice(1).map((b,j)=>[path[j],b]);
const transpose = path => [...steps(path),...steps(path).slice(0,-1).reverse()];
const initial = () => new Map(opening.map(([x,code])=>[BigInt(x),code]));
const labels = stocks => sites.map(x=>stocks.get(BigInt(x)));
const answer = stocks => triples.findIndex(t=>labels(stocks).every((code,i)=>code===(t.includes(i)?4:5)));

function verify({stocks,field}){
    const div = new Map([...stocks.keys()].map(x=>[x,0]));
    let background=0, cost=0;
    for (const [a,b] of edges) {
        const f=field.read(a,b);
        assert.equal(f.d,1n);
        const n=Number(f.n);
        assert.deepEqual(field.read(b,a),rational(-n));
        div.set(BigInt(a),div.get(BigInt(a))+n);
        div.set(BigInt(b),div.get(BigInt(b))-n);
        if (active.has(key(a,b))) cost+=n*n;
        else background+=n*n;
    }
    for (const [x,d] of div) assert.equal(d,charge(stocks.get(x)));
    return {background,cost};
}

let booked=0;
function swap({stocks,field},path) {
    for (const [a,b] of transpose(path)) {
        const r=field.compare(kernel,"exchange",stocks,a,b,0);
        assert.equal(r.term.amplitudeHalves,2);
        assert.deepEqual(r.peer,rational(-r.outward.n));
        booked++;
    }
}

function clone({stocks,field}) {
    return {stocks:new Map(stocks),field:new ElectricField(edges,[],edges.map(([a,b])=>[a,b,field.read(a,b)]))};
}
function advanced(stock){
    for (const [,a,b] of source) {
        stock.set(BigInt(a),5);
        stock.set(BigInt(b),4);
    }
    for (const path of transfers) {
        const a=BigInt(path[0]), b=BigInt(path.at(-1)), v=stock.get(a);
        stock.set(a,stock.get(b));
        stock.set(b,v);
    }
    assert.deepEqual(labels(stock),[5,5,4,5,5,4,4]);
    return stock;
}
function target(triple) {
    const stocks=advanced(initial());
    const field=new ElectricField(edges);
    sites.forEach((x,i)=>stocks.set(BigInt(x),triple.includes(i)?4:5));
    physical.forEach(([a,b],k)=>{
        const count=distal[k].filter(j=>!triple.includes(j)).length;
        field.write(a,b,rational(3*count-offsets[k]));
    });
    for (const path of paths) for (const [a,b] of steps(path)){
        assert.ok(!active.has(key(a,b)));
        const f=field.read(a,b);
        field.write(a,b,rational(f.n+1n));
    }
    if (triple.length===3) assert.deepEqual(field.enclosed([...sites,...refs.slice(0,9)]),rational(-3));
    assert.deepEqual(field.enclosed(refs.slice(9)),rational(3));
    return {stocks,field};
}
function checked(actual) {
    const j=answer(actual.stocks);
    assert.ok(j>=0);
    const expected=basis[j];
    assert.deepEqual(actual.stocks,expected.stocks);
    assert.deepEqual(actual.field.seams,expected.field.seams);
    return j;
}
const basis=triples.map(target);
const costs=basis.map(verify);
const backgrounds=new Set(costs.map(c=>c.background));
assert.equal(backgrounds.size,1);
const reference=target([2,5,6]);
for (const route of [...transfers].reverse()) swap(reference,route);
const production={stocks:initial(),field:reference.field};
verify(production);
const launches={};
for (let branch=0;branch<64;branch++) {
    const record=clone(production);
    const strict=[],coins=[];
    let sign=1;
    for (const [rank,a,b] of appointments){
        const terms=materialTerms(kernel,"repair",record.stocks.get(BigInt(a)),record.stocks.get(BigInt(b)));
        const choice=terms.length===4?(branch>>(2*strict.length))&3:0;
        const {term}=record.field.compare(kernel,"repair",record.stocks,a,b,choice);
        if (terms.length===4) {
            strict.push([rank,a,b]);
            coins.push(term.coin);
            sign*=term.amplitudeHalves;
        } else assert.deepEqual([term.amplitudeHalves,term.changeThirds],[2,0]);
    }
    assert.deepEqual(strict,source);
    verify(record);
    for (const path of transfers) swap(record,path);
    const col=checked(record);
    const name=coins.join("");
    launches[name]??=Array(35).fill(0);
    assert.equal(launches[name][col],0);
    launches[name][col]=sign;
}
assert.equal(Object.keys(launches).length,8);
for (const signs of Object.values(launches)) assert.deepEqual(signs,launches["000"]);
const permutations=transpositions.map(path=>basis.map(start=>{
    const trial=clone(start);
    swap(trial,path);
    return checked(trial);
}));
const probeReadings=layout.probes.map((probe,j)=>{
    const shortPath=layout.probe_paths[j][0];
    const before=steps(shortPath).map(([a,b])=>Number(basis[0].field.read(b,a).n)).reverse();
    const companion=triples.map(triple=>{
        // Complement all seven weak tips and put the extra lower on the probe.
        const trial=target(sites.map((x,k)=>k).filter(k=>!triple.includes(k)));
        trial.stocks.set(BigInt(probe),5);
        for (const [a,b] of steps(shortPath)) {
            const f=trial.field.read(a,b);
            trial.field.write(a,b,rational(f.n-3n));
        }
        assert.deepEqual(trial.field.enclosed([...sites,...refs.slice(0,9)]),rational(0));
        assert.deepEqual(trial.field.enclosed([probe]),rational(-3));
        return trial;
    });
    const after=steps(shortPath).map(([a,b])=>Number(companion[0].field.read(b,a).n)).reverse();
    const neutral=companion.map(verify);
    assert.deepEqual(neutral.map(x=>x.cost),costs.map(x=>x.cost));
    assert.equal(new Set(neutral.map(x=>x.background)).size,1);
    const all=[...basis,...companion];
    const check = (trial) => {
        const index=all.findIndex(other=>sites.every(x=>
            trial.stocks.get(BigInt(x))===other.stocks.get(BigInt(x))));
        assert.ok(index>=0);
        assert.deepEqual(trial.stocks,all[index].stocks);
        assert.deepEqual(trial.field.seams,all[index].field.seams);
        return index;
    };
    const arms=layout.probe_paths[j].map(path=>all.map(origin=>{
        const trial=clone(origin);
        swap(trial,path);
        return check(trial);
    }));
    for (const [i,path] of transpositions.entries()) {
        companion.forEach((origin,k)=>{
            const trial=clone(origin);
            swap(trial,path);
            assert.equal(check(trial),35+permutations[i][k]);
        });
    }
    return {probe,before,after,neutral_exterior_squares:neutral[0].background,
        checked_probe_swaps:arms.length*all.length,
        neutral_transpositions:transpositions.length*companion.length,arms};
});
console.log(JSON.stringify({wasm_sha256:digest(wasm),reader_sha256:digest(readFileSync(reader)),
    primary_histories:64, reference_opening_flux:edges.map(([a,b])=>Number(production.field.read(a,b).n)),
    source_amplitudes_times_sqrt_eight:launches["000"],transfer_swaps:transfers.map(path=>transpose(path).length),
    compared_transposition_words:permutations.length*basis.length,booked_swaps:booked,
    common_exterior_squares:[...backgrounds][0],active_costs:costs.map(c=>c.cost),permutations,
    probe_readings:probeReadings}));
