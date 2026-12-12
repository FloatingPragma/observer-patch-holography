// Native five-weak-site preparation, on a common sharp tree and a closed-flux control.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const {path, halo, references, edges, parentLinks, schedule, returns} = JSON.parse(readFileSync(0, "utf8"));
const reader = resolve(process.argv[2], "docs/LSS/electric-field.js");
const wasm = readFileSync(resolve(process.argv[2], "docs/LSS/engine/lss.wasm"));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, rational, materialTerms} = await import(pathToFileURL(reader).href);
const hash = data => createHash("sha256").update(data).digest("hex");
const sites = [...new Set(edges.flat())];
const charge = label => kernel.electric_charge_thirds(label);
const bond = (left,right) => [Math.min(left,right),Math.max(left,right)].join(":");
const direct = new Set(path.slice(1).map((site,i) => bond(path[i],site)));
const steps = route => route.slice(1).map((dest,i) => [route[i],dest]);
const pulses = [-3,3,-3,-3]; // Signed half-thirds added along each forward edge.

function twice(f) {
    assert.ok(f.d === 1n || f.d === 2n);
    return Number(2n*f.n/f.d);
}

function word(labels, balanced) {
    const stocks = new Map(sites.map(site => [BigInt(site),0]));
    for (const site of halo) stocks.set(BigInt(site),4);
    references.forEach((site,i) => stocks.set(BigInt(site),1+i%3));
    labels.forEach((label,i) => stocks.set(BigInt(path[i]),label));
    const field = new ElectricField(edges);
    const q = new Map(sites.map(x => [x,charge(stocks.get(BigInt(x)))]));
    for (const [child,parent] of parentLinks) {
        field.write(child,parent,rational(q.get(child)));
        q.set(parent,q.get(parent)+q.get(child));
    }
    assert.equal(q.get(path[2]),0);
    if (balanced) {
        returns.forEach((back,i) => {
            assert.equal(back[0],path[i+1]);
            assert.equal(back.at(-1),path[i]);
            for (const [a,b] of steps([path[i],...back])) {
                const f = twice(field.read(a,b));
                field.write(a,b,rational(f+pulses[i],2));
            }
        });
    }
    return {field,stocks};
}

function verify({field,stocks}) {
    const divergence = new Map(sites.map(x => [x,0]));
    let exterior = 0;
    for (const [x,y] of edges) {
        const f = twice(field.read(x,y));
        assert.equal(f+twice(field.read(y,x)),0);
        divergence.set(x,divergence.get(x)+f);
        divergence.set(y,divergence.get(y)-f);
        if (!direct.has(bond(x,y))) exterior += f*f;
    }
    for (const [x,d] of divergence) assert.equal(d,2*charge(stocks.get(BigInt(x))));
    assert.deepEqual(field.enclosed([...path,...references.slice(0,6)]),rational(-3));
    assert.deepEqual(field.enclosed(references.slice(6)),rational(3));
    return exterior;
}

function key({stocks}) {
    return path.map((x,i) => stocks.get(BigInt(x)) === 4 ? i : "").join("");
}

function checked(actual,expected) {
    assert.deepEqual(actual.stocks,expected.stocks);
    assert.deepEqual(actual.field.seams,expected.field.seams);
    return verify(actual);
}

function panel(balanced) {
    const labels = new Map();
    for (let i=0;i<5;i++) for (let j=i+1;j<5;j++) {
        const letters = path.map((_,k) => k === i || k === j ? 4 : 5);
        labels.set(String(i)+j,letters);
    }
    const basis = new Map([...labels].map(([index,letters]) => [index,word(letters,balanced)]));
    const exterior = new Set();
    const flux = [], transitions = [];
    for (const state of basis.values()) {
        exterior.add(verify(state));
        flux.push(steps(path).map(([a,b]) => twice(state.field.read(a,b))));
    }
    for (const pair of labels.keys()) {
        const [i,j] = [...pair].map(Number);
        const approach = steps(path.slice(i,j+1));
        const exchanges = [...approach,...approach.slice(0,-1).reverse()];
        const permutation = [];
        for (const initial of labels.values()) {
            const moved = word(initial,balanced);
            for (const [a,b] of exchanges) {
                const r = moved.field.compare(kernel,"exchange",moved.stocks,a,b,0);
                assert.equal(r.term.amplitudeHalves,2);
            }
            const final = key(moved);
            exterior.add(checked(moved,basis.get(final)));
            permutation.push(final);
        }
        transitions.push(permutation);
    }
    const launches = [];
    for (const single of [0,2,4]) {
        const first = [0,6,0,6,0];
        first[single] = 5;
        const outcomes = {};
        let strict;
        for (let k=0;k<16;k++) {
            const birth = word(first,balanced);
            verify(birth);
            const pairs = [], coins = [];
            let sign = 1;
            for (const {a,b,rank} of schedule) {
                const terms = materialTerms(kernel,"repair",birth.stocks.get(BigInt(a)),birth.stocks.get(BigInt(b)));
                const branch = terms.length === 4 ? (k >> (2*pairs.length)) & 3 : 0;
                const {term} = birth.field.compare(kernel,"repair",birth.stocks,a,b,branch);
                if (terms.length === 4) {
                    pairs.push(rank);
                    coins.push(term.coin);
                    sign *= term.amplitudeHalves;
                } else {
                    assert.deepEqual([term.amplitudeHalves,term.changeThirds],[2,0]);
                }
            }
            assert.equal(pairs.length,2);
            if (strict) assert.deepEqual(pairs,strict);
            strict = pairs;
            const final = key(birth);
            exterior.add(checked(birth,basis.get(final)));
            const coin = coins.join("");
            outcomes[coin] ??= Array(labels.size).fill(0);
            const index = [...labels.keys()].indexOf(final);
            assert.equal(outcomes[coin][index],0);
            outcomes[coin][index] = sign;
        }
        assert.equal(Object.keys(outcomes).length,4);
        for (const amplitudes of Object.values(outcomes)) assert.deepEqual(amplitudes,outcomes["00"]);
        launches.push({single, strict_ranks: strict, conditional_amplitudes_times_two: outcomes["00"]});
    }
    assert.equal(exterior.size,1);
    return {launches, upper_pairs: [...labels.keys()], twice_path_flux: flux,
        common_exterior_times_144: [...exterior][0], transitions};
}

console.log(JSON.stringify({wasm_sha256: hash(wasm), reader_sha256: hash(readFileSync(reader)),
    tree: panel(false), balanced: panel(true)}));
