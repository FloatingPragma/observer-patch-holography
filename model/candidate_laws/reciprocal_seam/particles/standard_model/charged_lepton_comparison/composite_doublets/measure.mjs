// Read the enrolled slice. All subsequent matter, transfers and detectors are fresh preparations.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {closeSync, openSync, readFileSync, readSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [collider, run] = process.argv.slice(2);
assert.ok(collider && run, "Pass the Collider checkout and the Level 202 run directory.");
const law = new URL("../../../../", import.meta.url);
const sha = data => createHash("sha256").update(data).digest("hex");
const manifest = readFileSync(resolve(run, "manifest.json"));
const fixture = JSON.parse(readFileSync(new URL("openwave/row_02/electron_weighing/free_scale/words.json", law)));
const chartBytes = readFileSync(new URL("openwave/row_30/collective-wiring.json", law));
const chart = JSON.parse(chartBytes);
assert.equal(sha(manifest), "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac");
assert.equal(sha(manifest), fixture.manifest_sha256);
assert.equal(sha(chartBytes), fixture.wiring_sha256);
const {sites, edges, colour_owners: references} = fixture;
const pairs = path => path.slice(1).map((site, i) => [path[i], site]);
const weak = [...fixture.source_owners, ...chart.faces[1].slice(0, 4)];
const colour = [1557806145, 1557806850, 1557806862, 1557806857, 1557806859, 1557806858];
assert.equal(new Set([...weak, ...colour, ...references]).size, 15);

const descriptors = new Map();
function row(file, width, index) {
    if (!descriptors.has(file)) descriptors.set(file, openSync(resolve(run, "material", file), "r"));
    const buffer = Buffer.alloc(width);
    assert.equal(readSync(descriptors.get(file), buffer, 0, width, index * width), width);
    return buffer;
}
const nOwners = JSON.parse(manifest).owners;
function lookup(key) {
    let lo = 0, hi = nOwners;
    while (lo < hi) {
        const mid = Math.floor((lo + hi) / 2);
        if (Number(row("keys.u64", 8, mid).readBigUInt64LE()) < key) lo = mid + 1;
        else hi = mid;
    }
    assert.equal(Number(row("keys.u64", 8, lo).readBigUInt64LE()), key);
    assert.equal(row("core-mask.u8", 1, lo)[0], 1);
    return lo;
}
const indices = new Map(sites.map(site => [site, lookup(site)]));
function witness(a, b) {
    const i = indices.get(a), j = indices.get(b);
    const peers = row("neighbors.u32", 12, i);
    const slot = [0, 1, 2].find(s => peers.readUInt32LE(4*s) === j);
    assert.notEqual(slot, undefined);
    const back = row("reverse.u8", 3, i)[slot];
    assert.equal(row("neighbors.u32", 12, j).readUInt32LE(4*back), i);
    assert.equal(row("reverse.u8", 3, j)[back], slot);
    const left = row("rows.u8", 48, i), right = row("rows.u8", 48, j);
    assert.ok((left[7] & (1 << slot)) && (right[7] & (1 << back)));
    const outward = row("electric.i8", 8, i).readInt8(slot);
    assert.notEqual(outward, -128);
    assert.ok(outward === -row("electric.i8", 8, j).readInt8(back));
    const rank = left.readUInt16LE(8+2*slot);
    assert.equal(rank, right.readUInt16LE(8+2*back));
    return {owners: [a, b], slots: [slot, back], rank, receipts: [left[4+slot], right[4+back]], outward};
}
edges.forEach(([a, b]) => witness(a, b));
const source = witness(...weak.slice(0, 2));
assert.equal(source.rank, 49);
assert.deepEqual(source.receipts, chart.source.receipts);
function archivedCut(offset) {
    const owners = [...weak.slice(offset,offset+3), ...colour.slice(offset,offset+3)];
    const loadAndCharge = owners.map(x => {
        const index = indices.get(x);
        return [row("rows.u8",48,index)[1], row("electric.i8",8,index).readInt8(6)];
    });
    const match = loadAndCharge.every(([load]) => load === 1)
        && loadAndCharge.slice(0,3).map(([,q]) => q).sort((a,b) => a-b).join() === "-3,-3,0"
        && loadAndCharge.slice(3).every(([,q]) => q === 1);
    return {owners, settled_load_and_shot_zero_charge_thirds: loadAndCharge, matches_sharp_inventory: match};
}
const archived = [archivedCut(0), archivedCut(3)];
for (const descriptor of descriptors.values()) closeSync(descriptor);

const root = resolve(collider, "docs/LSS");
const wasm = readFileSync(resolve(root, "engine/lss.wasm"));
const reader = resolve(root, "electric-field.js");
assert.equal(sha(wasm), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(sha(readFileSync(reader)), fixture.reader_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, materialTerms, rational, showFraction} = await import(pathToFileURL(reader).href);
const charge = Array.from({length: 7}, (_, i) => kernel.electric_charge_thirds(i));
assert.deepEqual(charge, [0, 1, 1, 1, 0, -3, -3]);

// Give every material word a common flux convention. Both open delivery paths belong to
// this tree. A full swap on any of their edges then gives the same balanced terminal word
// as direct preparation, including the link records. All unused exterior flux stays zero.
const graph = new Map(sites.map(x => [x, []]));
const group = new Map(sites.map(x => [x, x]));
function head(x) {
    while (group.get(x) !== x) x = group.get(x);
    return x;
}
for (const [a, b] of [...pairs(weak), ...pairs(colour), ...edges]) {
    assert.ok(edges.some(([x, y]) => (x === a && y === b) || (x === b && y === a)));
    if (head(a) === head(b)) continue;
    group.set(head(a), head(b));
    graph.get(a).push(b);
    graph.get(b).push(a);
}
assert.equal(new Set(sites.map(head)).size, 1);
function balanced(stocks) {
    const field = new ElectricField(edges, chart.faces);
    function collect(site, parent) {
        let q = charge[stocks.get(BigInt(site))];
        for (const child of graph.get(site)) if (child !== parent) q += collect(child, site);
        if (parent !== null) field.write(site, parent, rational(q));
        return q;
    }
    assert.equal(collect(sites[0], null), 0);
    return field;
}
function blank() {
    const stocks = new Map(sites.map(x => [BigInt(x), 0]));
    references.forEach((x, i) => stocks.set(BigInt(x), 1+i));
    return stocks;
}
function checkGauss({stocks, field}) {
    for (const [x, s] of stocks) assert.deepEqual(field.enclosed([x]), rational(charge[s]));
}
function checkWord(state) {
    checkGauss(state);
    const expected = balanced(state.stocks);
    for (const [a, b] of edges) assert.deepEqual(state.field.read(a, b), expected.read(a, b));
}
function book(state, operation, a, b, branch = 0) {
    const r = state.field.compare(kernel, operation, state.stocks, a, b, branch);
    assert.deepEqual(r.peer, rational(-r.outward.n, r.outward.d));
    if (operation === "exchange") assert.equal(r.term.amplitudeHalves, 2);
    return r.term;
}
const permutations = [[1,2,3], [1,3,2], [2,1,3], [2,3,1], [3,1,2], [3,2,1]];
function prepare(permutation, weakCodes, offset = 0) {
    const stocks = blank();
    for (let i = 0; i < 3; i++) {
        stocks.set(BigInt(colour[offset+i]), permutation[i]);
        stocks.set(BigInt(weak[offset+i]), weakCodes[i]);
    }
    return {stocks, field: balanced(stocks)};
}
function lowerSector(upper) {
    return [0, 1, 2].map(i => i === upper ? 4 : 5);
}
function readUpper(state, offset) {
    const observed = weak.slice(offset, offset+3).map(x => {
        const code = state.stocks.get(BigInt(x));
        assert.ok(code === 4 || code === 5);
        return Number(state.field.enclosed([x]).n);
    });
    assert.deepEqual([...observed].sort((a,b) => a-b), [-3, -3, 0]);
    return observed.indexOf(0);
}
function shiftBlock(state, path) {
    for (let shift = 0; shift < 3; shift++) {
        for (let i = shift+2; i >= shift; i--) {
            assert.equal(state.stocks.get(BigInt(path[i+1])), 0);
            book(state, "exchange", path[i], path[i+1]);
        }
    }
}
function birthVector(first, offset) {
    // Read the native signed strict column on both collar-coin outcomes. The lower at
    // the third site, the three colour tips and the reference charges are already there.
    const codes = [5, 5, 5];
    codes[first] = 0;
    codes[first+1] = 6;
    const byCoin = [[0,0,0], [0,0,0]];
    for (let branch = 0; branch < 4; branch++) {
        const state = prepare(permutations[0], codes, offset);
        const term = book(state, "repair", weak[offset+first], weak[offset+first+1], branch);
        checkWord(state);
        byCoin[term.coin][readUpper(state, offset)] = term.amplitudeHalves;
    }
    assert.deepEqual(byCoin[0], byCoin[1]);
    return byCoin[0];
}
const singlet = birthVector(0, 0), otherBirth = birthVector(1, 0);
assert.deepEqual(singlet, birthVector(0, 3));
assert.deepEqual(otherBirth, birthVector(1, 3));
const quartet = [1, 1, 1];
const dot = (a,b) => a.reduce((sum, x, i) => sum + x*b[i], 0);
const fraction = (n,d=1) => showFraction(rational(n,d));
const probability = (a,b) => fraction(dot(a,b)**2, dot(a,a)*dot(b,b));
assert.equal(dot(singlet, quartet), 0);

const observed = [], swaps = [[], []], electric = [];
function work36(field) {
    return edges.reduce((sum, [a,b]) => {
        const r = field.read(a,b);
        assert.equal(r.d, 1n);
        return sum + Number(r.n)**2;
    }, 0);
}
const loop = chart.faces[1];
for (const [serial, permutation] of permutations.entries()) for (let upper = 0; upper < 3; upper++) {
    const state = prepare(permutation, lowerSector(upper));
    checkWord(state);
    const homeCut = [...weak.slice(0,3), ...colour.slice(0,3)];
    const receivingCut = [...weak.slice(3), ...colour.slice(3)];
    assert.deepEqual(state.field.enclosed(homeCut), rational(-3));
    assert.deepEqual(state.field.enclosed(receivingCut), rational(0));
    assert.ok(receivingCut.every(s => state.stocks.get(BigInt(s)) === 0));
    for (const [a,b] of edges) {
        const before = [state.stocks.get(BigInt(a)), state.stocks.get(BigInt(b))];
        const t = book(state, "repair", a, b);
        assert.deepEqual([t.left, t.right, t.amplitudeHalves, t.changeThirds], [...before, 2, 0]);
    }
    shiftBlock(state, weak);
    shiftBlock(state, colour);
    checkWord(state);
    assert.deepEqual(state.field.enclosed(homeCut), rational(0));
    assert.deepEqual(state.field.enclosed(receivingCut), rational(-3));
    assert.deepEqual(colour.slice(3).map(x => state.stocks.get(BigInt(x))), permutation);
    const arrived = readUpper(state, 3);
    assert.equal(arrived, upper);
    if (serial === 0) observed.push(arrived);
    for (const first of [0,1]) {
        const [x,y] = weak.slice(3+first,5+first);
        book(state, "exchange", x, y);
        checkWord(state);
        if (serial === 0) swaps[first].push(readUpper(state, 3));
        book(state, "exchange", y, x);
        checkWord(state);
    }
    if (serial === 0) {
        const readings = [];
        for (const winding of [0,1,-1]) {
            const field = balanced(state.stocks);
            for (const [a,b] of pairs([...loop, loop[0]])) {
                field.write(a,b,rational(field.read(a,b).n + BigInt(3*winding)));
            }
            checkGauss({stocks: state.stocks, field});
            readings.push(work36(field));
        }
        electric.push(readings);
    }
}
function permute(v, permutation) {
    const moved = [0,0,0];
    permutation.forEach((dest, i) => {moved[dest] = v[i];});
    return moved;
}
// Controlled identity versus native full exchange, recombined with signs + and -.
// Keeping the bright output preserves coherence across the entire even subspace,
// including the two-lower word on which the exchange is the identity.
function parityProbability(v, which, sign) {
    const moved = permute(v, swaps[which]);
    const output = v.map((x,i) => x + sign*moved[i]);
    return fraction(dot(output, output), 4*dot(v,v));
}
const exchangedBirth = permute(otherBirth, swaps[0]);
const pairEven = otherBirth.map((x,i) => x + exchangedBirth[i]);
assert.deepEqual(pairEven, [1,1,-2]);
assert.equal(dot(pairEven, quartet), 0);
assert.equal(dot(pairEven, singlet), 0);
assert.equal(parityProbability(otherBirth,0,+1), "3/4");
function record(v) {
    const arriving = permute(v, observed);
    const odd = swaps.map((_,i) => parityProbability(arriving,i,-1));
    assert.deepEqual(odd, [probability(singlet, arriving), probability(otherBirth, arriving)]);
    return {
        amplitudes_before_normalization: v,
        probabilities_receiver_1_2_3_finds_one_neutral: arriving.map(x => fraction(x*x, dot(v,v))),
        pair_12_odd_exchange_probability: odd[0], pair_23_odd_exchange_probability: odd[1],
        pair_12_odd_if_neutral_location_was_copied: fraction(arriving[0]**2 + arriving[1]**2, 2*dot(v,v))
    };
}
const after23 = permute(singlet, swaps[1]);
assert.equal(probability(singlet, after23), "1/4");
assert.equal(probability(pairEven, after23), "3/4");
const gaps = [0,1,2].map(i => electric[0][i]-electric[1][i]);
assert.equal(Math.abs(gaps[1]-gaps[0]), 18);
assert.equal(gaps[2]-gaps[0], -(gaps[1]-gaps[0]));

// Test the physical exchange interpretation on independently prepared identical copies.
// The two endpoints of each five-swap word are exchanged and its intermediate sites restored.
const freeSites = sites.filter(x => ![...weak,...colour,...references].includes(x));
const secondReference = freeSites.slice(0,3);
const columns = permutations.flatMap((colourWord, k) => [0,1,2].map(upper => ({
    colourWord, upper, sign: [1,-1,-1,1,1,-1][k]
})));
function twoCopies(first, second) {
    const stocks = blank();
    secondReference.forEach((x,i) => stocks.set(BigInt(x),i+1));
    for (const [offset, word] of [[0,first],[3,second]]) for (let i = 0; i < 3; i++) {
        stocks.set(BigInt(colour[offset+i]),word.colourWord[i]);
        stocks.set(BigInt(weak[offset+i]),lowerSector(word.upper)[i]);
    }
    return {stocks, field: balanced(stocks)};
}
const exchangeWord = [];
for (const path of [weak,colour]) for (let i = 0; i < 3; i++) {
    const hops = pairs(path.slice(i,i+4));
    exchangeWord.push(...hops,...hops.slice(0,-1).reverse());
}
function blockFringe(left, right, antisymmetric) {
    const amplitudes = columns.map(a => columns.map(b => a.sign*b.sign*(
        left[a.upper]*right[b.upper] - (antisymmetric ? right[a.upper]*left[b.upper] : 0))));
    let overlap = 0, norm = 0;
    for (const [i,row] of amplitudes.entries()) for (const [j,amp] of row.entries()) {
        overlap += amp*amplitudes[j][i];
        norm += amp**2;
    }
    return {exchange_overlap: fraction(overlap,norm), dark_port_probability: fraction(norm-overlap,2*norm)};
}
for (const first of columns) for (const second of columns) {
    const state = twoCopies(first, second);
    for (const [a,b] of exchangeWord) book(state,"exchange",a,b);
    const expected = twoCopies(second, first);
    assert.deepEqual(state.stocks,expected.stocks);
    assert.deepEqual(state.field.seams,expected.field.seams);
}
const blockComparisons = [blockFringe(singlet,singlet,false),blockFringe(pairEven,pairEven,false),
    blockFringe(singlet,pairEven,true)];
assert.deepEqual(blockComparisons.map(x=>x.exchange_overlap),["1","1","-1"]);
console.log(JSON.stringify({
    release: "20261203-electric-seams-v1", run: JSON.parse(manifest).run, manifest_sha256: sha(manifest),
    wasm_sha256: sha(wasm), electric_reader_sha256: sha(readFileSync(reader)), wiring_sha256: sha(chartBytes),
    source, observed_chart: {owners: sites.length, reciprocally_enrolled_seams: edges.length},
    archived_cuts_before_new_preparations: archived,
    weak_delivery_path: weak, colour_delivery_path: colour, held_reference_owners: references,
    preparation: "Three alternating colours and three weak stocks on six distinct sites. Sharp terms use one neutral and two lower weak stocks. Both paths and all sources are booked on fresh balanced copies.",
    transported_joint_basis_columns: permutations.length*observed.length, whole_stock_swaps_per_delivery: 18,
    cut_charge_thirds: {before_delivery: [-3,0], after_delivery: [0,-3]}, empty_receivers_if_withheld: 6,
    all_primary_contacts_quiet_per_joint_column: edges.length,
    preparations: {native_pair_12: record(singlet), native_pair_23: record(otherBirth),
        orthogonal_pair_even_doublet: record(pairEven), symmetric_quartet_control: record(quartet)},
    pair_23_birth_then_even_outcome_on_12: parityProbability(otherBirth,0,+1),
    exchange_of_weak_receivers_2_and_3: {
        neutral_site_permutation_zero_based: swaps[1], original_pair_echo: probability(singlet, after23),
        other_orthogonal_doublet_weight: probability(pairEven, after23)},
    whole_two_copy_exchange: {independent_joint_columns: columns.length**2, swaps: exchangeWord.length,
        extra_held_reference_owners: secondReference, independent_pair_odd_copies: blockComparisons[0],
        independent_pair_even_copies: blockComparisons[1], antisymmetric_two_preparation_control: blockComparisons[2]},
    held_electric_comparison: {oriented_loop: loop, applied_loop_thirds: [0,3,-3],
        thirty_six_times_work_rows_by_neutral_site: electric,
        signed_energy_gap_neutral_at_1_minus_at_2: gaps.map(x => fraction(x,36)),
        phase_per_c4_booking_at_h_one_third: gaps.map(x => fraction(x,108))}
}, null, 2));
