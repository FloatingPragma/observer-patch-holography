// Read every signed word using the Collider without advancing a magnetic face.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const {layout, words, generators} = JSON.parse(readFileSync(0, "utf8"));
const {tree, contacts, births, transfers, root, sites, inside, exterior, routes} = layout;
const edges = contacts.map(([, a, b]) => [a,b]);
const wasm = readFileSync(resolve(process.argv[2], "docs/LSS/engine/lss.wasm"));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const file = resolve(process.argv[2], "docs/LSS/electric-field.js");
const {materialTerms, ElectricField, rational} = await import(pathToFileURL(file).href);
const hash = data => createHash("sha256").update(data).digest("hex");
const charge = label => kernel.electric_charge_thirds(label);
const key = word => word.join("");
const index = new Map(words.map((word,i) => [key(word), i]));
let booked = 0;

function load(pairs) {
    const stocks = new Map(pairs.map(([x,k]) => [BigInt(x), k]));
    const field = new ElectricField(edges);
    const q = new Map(pairs.map(([x,k]) => [x, charge(k)]));
    for (const [a,b] of [...tree].reverse()) {
        field.write(b, a, rational(q.get(b)));
        q.set(a, q.get(a)+q.get(b));
    }
    assert.equal(q.get(root), 0);
    return {stocks,field};
}
function clone({stocks,field}) {
    const copy = new ElectricField([]);
    copy.seams = new Map(field.seams);
    return {stocks:new Map(stocks),field:copy};
}
function measure({stocks,field}) {
    const div = new Map(Array.from(stocks.keys(), x => [x,0]));
    let squares = 0;
    for (const [x,y] of edges) {
        const f = field.read(x,y), g = field.read(y,x);
        assert.equal(f.d,1n);
        assert.equal(f.n,-g.n);
        const value = Number(f.n);
        div.set(BigInt(x),div.get(BigInt(x))+value);
        div.set(BigInt(y),div.get(BigInt(y))-value);
        squares += value*value;
    }
    for (const [x,v] of div) assert.equal(v,charge(stocks.get(x)));
    assert.deepEqual(field.enclosed(inside),rational(-3));
    assert.deepEqual(field.enclosed(exterior),rational(3));
    return squares;
}
function exchange({stocks,field}, path) {
    const chain = path.slice(1).map((x,i) => [path[i],x]);
    for (const [a,b] of chain.concat(chain.slice(0,-1).reverse())) {
        const result = field.compare(kernel,"exchange",stocks,a,b,0);
        assert.equal(result.term.amplitudeHalves,2);
        assert.equal(result.peer.n,-result.outward.n);
        booked++;
    }
}
const basis = words.map(word => {
    const pairs = new Map(layout.template);
    sites.forEach((x,i) => pairs.set(x, word.includes(i) ? 4 : 5));
    return load([...pairs]);
});
const costs = basis.map(measure);
function address({stocks,field}) {
    const word = sites.flatMap((x,i) => stocks.get(BigInt(x)) === 4 ? [i] : []);
    const j = index.get(key(word));
    assert.notEqual(j,undefined);
    assert.deepEqual(stocks, basis[j].stocks);
    assert.deepEqual(field.seams, basis[j].field.seams);
    return j;
}

// Every supported opening has a matching Gauss field. Exhaust the joint signs
// and compare each transported result with a separately loaded basis column.
const production = load(layout.initial);
const openingWork = measure(production);
const launches = new Map();
for (let n = 0; n < 4**births.length; n++) {
    const sample = clone(production);
    const {stocks,field} = sample;
    const strict = [], flags = [];
    let sign = 1;
    for (const [rank,a,b] of contacts) {
        const terms = materialTerms(kernel, "repair", stocks.get(BigInt(a)), stocks.get(BigInt(b)));
        const k = terms.length === 4 ? n >> (2 * strict.length) & 3 : 0;
        const {term} = field.compare(kernel, "repair", stocks, a, b, k);
        if (terms.length === 4) {
            strict.push([rank,a,b]);
            flags.push(term.coin);
            sign *= term.amplitudeHalves;
        } else {
            assert.equal(term.amplitudeHalves,2);
            assert.equal(term.changeThirds,0);
        }
    }
    assert.deepEqual(strict,births);
    measure(sample);
    for (const path of transfers) exchange(sample,path);
    const j = address(sample);
    const flag = flags.join("");
    if (!launches.has(flag)) launches.set(flag,Array(words.length).fill(0));
    const row = launches.get(flag);
    assert.equal(row[j],0);
    row[j] = sign;
}
assert.equal(launches.size,16);
for (const v of launches.values()) assert.deepEqual(v,launches.get("0000"));
const permutations = routes.map((path,k) => {
    assert.deepEqual([path[0],path.at(-1)],generators[k].map(i => sites[i]));
    return basis.map(source => {
        const trial = clone(source);
        exchange(trial,path);
        return address(trial);
    });
});
const alternative = layout.changed_reference.length === 0 ? [] : basis.map(source => {
    const trial = clone(source);
    exchange(trial,layout.changed_reference);
    const squares = measure(trial);
    exchange(trial,layout.changed_reference);
    address(trial);
    return squares;
});

console.log(JSON.stringify({
    wasm_sha256:hash(wasm), reader_sha256:hash(readFileSync(file)),
    primary_histories:4**births.length, common_signed_coin_columns:launches.size,
    source_times_four:launches.get("0000"), opening_squares:openingWork,
    opening_flux_in_tree_order:tree.map(([x,y]) => Number(production.field.read(x,y).n)),
    squares:costs, changed_reference_squares:alternative,
    exchange_columns:routes.length*words.length, booked_elementary_exchanges:booked,
    permutations
}));
