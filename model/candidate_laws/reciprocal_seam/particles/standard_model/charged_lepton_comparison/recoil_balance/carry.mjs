// Full-swap transfer of five weak and six colour stocks, with the charge link
// included in every column. All three spectators on the return path stay fixed.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const {track, arms, back, spectators, schedule, edges} = JSON.parse(readFileSync(0, "utf8"));
const ldc = resolve(process.argv[2], "docs/LSS");
const reader = resolve(ldc, "electric-field.js");
const {ElectricField, rational, materialTerms} = await import(pathToFileURL(reader).href);
const binary = readFileSync(resolve(ldc, "engine/lss.wasm"));
const hash = x => createHash("sha256").update(x).digest("hex");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const charge = x => kernel.electric_charge_thirds(x);
const steps = path => path.slice(1).map((v,i) => [path[i],v]);
const transposition = path => [...steps(path),...steps(path).slice(0,-1).reverse()];
const sites = [...new Set(edges.flat())];
const colors = [[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
const basis = [];
for (let a=0;a<5;a++) for (let b=a+1;b<5;b++) basis.push([a,b]);
const labels = basis.map(pair => Array.from({length:5}, (_,j) => pair.includes(j)?4:5));
const windowOf = n => track.slice(n,n+5);
const packet = n => [...windowOf(n), ...arms[n], ...arms[n+2]];
const twice = f => {
    assert.equal((2n*f.n)%f.d,0n);
    return Number(2n*f.n/f.d);
};
function prepare(n, weak, left, right) {
    const stocks = new Map(sites.map(x => [BigInt(x),0]));
    for (const [x,s] of spectators) stocks.set(BigInt(x),s);
    const body = packet(n);
    [...weak,...left,...right].forEach((s,i) => stocks.set(BigInt(body[i]),s));
    const field = new ElectricField(edges);
    const q = new Map(sites.map(x => [x,charge(stocks.get(BigInt(x)))]));
    for (const [j,arm] of arms.entries()) {
        for (const [a,b] of steps([track[j+1], ...arm]).reverse()) {
            field.write(b,a,rational(q.get(b)));
            q.set(a,q.get(a)+q.get(b));
        }
    }
    // Use the signed circuit starting just before the first weak address.
    const circuit = [...track,...back.slice(0,-1).reverse()];
    let flux = 3;
    for (const [a,b] of steps(circuit)) {
        flux += 2*q.get(a);
        field.write(a,b,rational(flux,2));
    }
    assert.equal(flux,3);
    return {field,stocks};
}
function read({field,stocks},n) {
    const out = new Map(sites.map(x=>[x,0]));
    let work = 0;
    for (const [a,b] of edges) {
        const u = twice(field.read(a,b));
        assert.equal(u+twice(field.read(b,a)),0);
        work += u*u;
        out.set(a,out.get(a)+u);
        out.set(b,out.get(b)-u);
    }
    for (const [x,q] of out) assert.equal(q,2*charge(stocks.get(BigInt(x))));
    assert.deepEqual(field.enclosed(packet(n)),rational(-3));
    assert.deepEqual(field.enclosed(spectators.map(([x])=>x)),rational(3));
    const aperture = steps(windowOf(n)).map(([a,b])=>twice(field.read(a,b)));
    return {aperture,work};
}
function toNext(n) {
    const word = steps(track.slice(n,n+6)).reverse();
    for (const j of [n,n+2]) for (let k=1;k<=3;k++) {
        const path = [...arms[j].slice(0,k).reverse(),track[j+1],track[j+2],...arms[j+1].slice(0,k)];
        word.push(...transposition(path));
    }
    return word;
}
const forward = Array.from({length:6},(_,n)=>toNext(n));
const close = forward.flat().reverse();
let swaps = 0;
function exchange(pair, route) {
    for (const [a,b] of route) {
        const {term,outward,peer} = pair.field.compare(kernel,"exchange",pair.stocks,a,b,0);
        assert.equal(term.amplitudeHalves,2);
        assert.equal(twice(outward)+twice(peer),0);
        swaps++;
    }
}
function matched(x,y) {
    assert.deepEqual(x.stocks,y.stocks);
    assert.deepEqual(x.field.seams,y.field.seams);
}
function which({stocks},n) {
    const weak = windowOf(n).map(x=>stocks.get(BigInt(x)));
    const k = labels.findIndex(w=>w.every((a,i)=>a===weak[i]));
    assert.ok(k>=0);
    return k;
}

// At fixed colour order, check all incoming signs of the two native births.
// No choice of the colour order enters the strict guard.
const launch = [];
for (const single of [0,2,4]) {
    const opening = [0,6,0,6,0];
    opening[single] = 5;
    const coins = {};
    let ranks;
    for (let k=0;k<16;k++) {
        const initial = prepare(3,opening,colors[0],colors[0]);
        const strict = [], readings = [];
        let sign = 1;
        for (const {a,b,rank} of schedule) {
            const {stocks,field} = initial;
            const terms = materialTerms(kernel,"repair",stocks.get(BigInt(a)),stocks.get(BigInt(b)));
            const branch = terms.length===4 ? (k>>(2*strict.length))&3 : 0;
            const {term} = field.compare(kernel,"repair",stocks,a,b,branch);
            if (terms.length===4) {
                strict.push(rank);
                readings.push(term.coin);
                sign *= term.amplitudeHalves;
            } else assert.deepEqual([term.amplitudeHalves,term.changeThirds],[2,0]);
        }
        assert.equal(strict.length,2);
        if (ranks) assert.deepEqual(ranks,strict);
        ranks = strict;
        const index = which(initial,3);
        matched(initial,prepare(3,labels[index],colors[0],colors[0]));
        const key = readings.join("");
        coins[key] ??= Array(10).fill(0);
        assert.equal(coins[key][index],0);
        coins[key][index] = sign;
    }
    assert.equal(Object.keys(coins).length,4);
    for (const word of Object.values(coins)) assert.deepEqual(word,coins["00"]);
    launch.push({single,strict_ranks:ranks,conditional_amplitudes_times_two:coins["00"]});
}

// The complete cycle and its inverse close on stock, field and spectator readings.
const prices = [], fluxes = [];
let placements = 0;
for (const [k,w] of labels.entries()) for (const left of colors) for (const right of colors) {
    const x = prepare(0,w,left,right);
    const records = [];
    for (let n=0;n<7;n++) {
        const {work,aperture} = read(x,n);
        records.push(work);
        if (fluxes[k]) assert.deepEqual(aperture,fluxes[k]);
        else fluxes[k] = aperture;
        exchange(x,n===6?close:forward[n]);
        matched(x,prepare((n+1)%7,w,left,right));
        placements++;
    }
    if (prices[k]) assert.deepEqual(prices[k],records);
    else prices[k] = records;
    for (const route of [close,...forward.slice().reverse()]) exchange(x,route.slice().reverse());
    matched(x,prepare(0,w,left,right));
}
const transfers = swaps;
const actions = [];
for (const [i,j] of basis) {
    const table = [];
    for (let n=0;n<7;n++) {
        const row = [];
        for (const w of labels) {
            const initial = prepare(n,w,colors[0],colors[0]);
            exchange(initial,transposition(windowOf(n).slice(i,j+1)));
            const k = which(initial,n);
            matched(initial,prepare(n,labels[k],colors[0],colors[0]));
            row.push(k);
        }
        if (n>0) assert.deepEqual(row,table);
        else table.push(...row);
    }
    actions.push(table);
}
const sharp = [];
for (let i=0;i<7;i++) for (let j=0;j<7;j++) {
    const [swap] = materialTerms(kernel,"exchange",i,j);
    assert.deepEqual([swap.left,swap.right,swap.amplitudeHalves,swap.changeThirds],
        [j,i,2,charge(j)-charge(i)]);
    const repair = materialTerms(kernel,"repair",i,j);
    if (i<6 && j<6) assert.deepEqual([repair.length,repair[0].left,repair[0].right,
        repair[0].amplitudeHalves,repair[0].changeThirds],[1,i,j,2,0]);
    sharp.push([i,j,swap.changeThirds]);
}
console.log(JSON.stringify({wasm:hash(binary),reader:hash(readFileSync(reader)),
    ordinary_single_and_vacancy_columns:36,sharp_swaps:sharp,launch,
    colour_orders:colors.length**2,placements,transfer_gates_and_inverses:transfers,
    internal_gates:swaps-transfers,word_lengths:[...forward,close].map(z=>z.length),
    work_times_144:prices,twice_path_flux:fluxes,internal_dressed_permutations:actions}));
