// The caller supplies the two enrolled stars from the release. The only matter gate
// used here is a full joint swap of both stocks and their signed flux change.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const fixture = JSON.parse(readFileSync(0, "utf8"));
const {source, receiver, references, sites, edges, tree} = fixture;
const root = resolve(process.argv[2], "docs/LSS");
const binary = readFileSync(resolve(root, "engine/lss.wasm"));
const reader = resolve(root, "electric-field.js");
const digest = data => createHash("sha256").update(data).digest("hex");
const hashes = {wasm: digest(binary), electric_reader: digest(readFileSync(reader))};
assert.equal(hashes.wasm, "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(hashes.electric_reader, "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField, rational, materialTerms} = await import(pathToFileURL(reader).href);
const charge = Array.from({length:7}, (_, s) => kernel.electric_charge_thirds(s));
assert.deepEqual(charge, [0,1,1,1,0,-3,-3]);
const groups = [source,receiver].flatMap(s => [...s.weak, ...s.colour, s.probe]);
assert.equal(new Set([...groups,...references]).size, groups.length + references.length);
const graph = new Map(sites.map(x => [x,[]]));
for (const [a,b] of tree) {
    graph.get(a).push(b);
    graph.get(b).push(a);
}
function path(a,b,last) {
    if (a === b) return [];
    for (const next of graph.get(a)) {
        if (next === last) continue;
        const after = path(next,b,a);
        if (after) return [[a,next],...after];
    }
}
function transpose(a,b) {
    const outward = path(a,b);
    return outward.concat(outward.slice(0,-1).reverse());
}
function cycle(s) {
    const [x,y,z] = s.weak;
    return [...transpose(y,z),...transpose(x,y)];
}
const probeArms = station => station.weak.map(tip => transpose(tip,station.probe));
const emit = probeArms(source);
const catchArms = probeArms(receiver);
const delivery = [...source.weak,...source.colour].flatMap((x,i) =>
    transpose(x,[...receiver.weak,...receiver.colour][i]));
const frame = station => [...station.weak, ...station.colour];

function balanced(stocks) {
    const field = new ElectricField(edges);
    function visit(x, parent) {
        let total = charge[stocks.get(BigInt(x))];
        for (const y of graph.get(x)) if (y !== parent) total += visit(y,x);
        if (parent !== undefined) field.write(x,parent,rational(total));
        return total;
    }
    assert.equal(visit(sites[0]),0);
    return field;
}

let bookings = 0;
function apply(stocks, word) {
    const field = balanced(stocks);
    const result = new Map(stocks);
    for (const [a,b] of word) {
        const {outward,peer,term} = field.compare(kernel,"exchange",result,a,b,0);
        assert.equal(term.amplitudeHalves,2);
        assert.deepEqual(peer,rational(-outward.n,outward.d));
        bookings++;
    }
    // Equality here includes every intermediate station and every electric link.
    assert.deepEqual(field.seams,balanced(result).seams);
    return {stocks:result,field};
}
function checkPacket(state, station, colours, q) {
    const {stocks,field} = state;
    assert.deepEqual(field.enclosed(frame(station)),rational(q));
    assert.deepEqual(station.colour.map(x => stocks.get(BigInt(x))),colours);
    for (const [x,s] of stocks) assert.deepEqual(field.enclosed([x]),rational(charge[s]));
}
function pointer(stocks,station,marked,other) {
    const codes = station.weak.map(x => stocks.get(BigInt(x)));
    const slot = codes.indexOf(marked);
    assert.notEqual(slot,-1);
    assert.deepEqual(codes, codes.map((_,i) => i === slot ? marked : other));
    return slot;
}
function checkCycle(stocks,station,marked,other) {
    let copy = stocks;
    const first = pointer(stocks,station,marked,other);
    for (let n=1;n<=3;n++) {
        copy = apply(copy,cycle(station)).stocks;
        assert.equal(pointer(copy,station,marked,other),(first+n)%3);
    }
    assert.deepEqual(copy,stocks);
}

const colours = [[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
const empty = [0,0,0];
function prepare(colour,slot) {
    const single = colour[0] === 0;
    const initial = new Map(sites.map(x => [BigInt(x),0]));
    references.forEach((x,i) => initial.set(BigInt(x),1+i%3));
    source.weak.forEach((x,i) => initial.set(BigInt(x),
        single ? (slot === i ? 5 : 0) : (slot === i ? 4 : 5)));
    source.colour.forEach((x,i) => initial.set(BigInt(x),colour[i]));
    initial.set(BigInt(source.probe),4);
    initial.set(BigInt(receiver.probe),5);
    return initial;
}
function enumerate(colour) {
    const single = colour[0] === 0;
    const reactions = [];
    for (let i=0;i<3;i++) {
        const launch = prepare(colour,i);
        checkPacket({stocks:launch,field:balanced(launch)}, source, colour, -3);
        checkCycle(launch,source,single ? 5 : 4,single ? 0 : 5);
        // Ordinary service of any of the 38 contacts leaves this prepared word intact.
        for (const [a,b] of edges) {
            const left=launch.get(BigInt(a)),right=launch.get(BigInt(b));
            const [term] = materialTerms(kernel,"repair",left,right);
            assert.deepEqual([term.left,term.right,term.amplitudeHalves,term.changeThirds],
                [left,right,2,0]);
        }
        for (const [send,word] of emit.entries()) {
            const chargedProbe = apply(launch,word);
            if (chargedProbe.stocks.get(BigInt(source.probe)) !== 5) continue;
            checkPacket(chargedProbe,source,colour,0);
            const received = apply(chargedProbe.stocks,delivery);
            checkPacket(received,receiver,colour,0);
            checkPacket(received,source,empty,0);
            assert.ok(frame(source).every(x => !received.stocks.get(BigInt(x))));
            assert.equal(received.stocks.get(BigInt(source.probe)),5);
            assert.equal(received.stocks.get(BigInt(receiver.probe)),5);
            const j = pointer(received.stocks,receiver,single ? 4 : 5,single ? 0 : 4);
            checkCycle(received.stocks,receiver,single ? 4 : 5,single ? 0 : 4);
            const catches = [];
            for (const [arm,back] of catchArms.entries()) {
                const final = apply(received.stocks,back);
                if (final.stocks.get(BigInt(receiver.probe)) !== 4) continue;
                checkPacket(final,receiver,colour,-3);
                assert.equal(final.stocks.get(BigInt(source.probe)),5);
                const k = pointer(final.stocks,receiver,single ? 5 : 4,single ? 0 : 5);
                checkCycle(final.stocks,receiver,single ? 5 : 4,single ? 0 : 5);
                catches.push([arm,k]);
            }
            reactions.push({initial:i, source_arm:send, neutral:j, receive_arms_and_slots:catches});
        }
    }
    return reactions;
}
const single = enumerate(empty);
const full = colours.map(enumerate);
for (const result of full) assert.deepEqual(result,full[0]);
// After emission, with delivery withheld, the detector probe meets only vacancies.
for (const arm of catchArms) {
    const afterEmission = apply(prepare(colours[0],0),emit[1]).stocks;
    assert.equal(afterEmission.get(BigInt(source.probe)),5);
    const refused = apply(afterEmission,arm).stocks;
    assert.notEqual(refused.get(BigInt(receiver.probe)),4);
}
// The possible stock-count offsets commute with both the ordinary and the booked kernel.
const counts = [0,1,2,3,4,5,6].map(s => [Number(1<=s && s<=3),s===6 ? 2 : Number(s===4 || s===5)]);
let columns = 0;
for (const op of ["repair","exchange","withhold"]) for (let l=0;l<7;l++) for (let r=0;r<7;r++) {
    const terms = materialTerms(kernel,op,l,r);
    for (const t of terms) for (let i=0;i<2;i++)
        assert.equal(counts[l][i]+counts[r][i],counts[t.left][i]+counts[t.right][i]);
    columns++;
}
console.log(JSON.stringify({
    hashes, checked_ordered_input_columns:columns, source_arms:emit.map(a=>a.length),
    receiver_arms:catchArms.map(a=>a.length), booked_delivery_length:delivery.length,
    phase_of_each_full_exchange:"+1", reciprocal_swaps_checked:bookings,
    colour_permutations_checked:full.length, count_offsets_preserved:["colour","weak, double weight two"],
    single,three_weak:full[0]
}));
