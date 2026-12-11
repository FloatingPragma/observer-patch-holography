// Fresh sharp charge comparisons on the two archive-selected faces.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const face = JSON.parse(readFileSync(0, "utf8"));
const root = resolve(process.argv[2], "docs/LSS");
const bytes = readFileSync(resolve(root, "engine/lss.wasm"));
const reader = resolve(root, "electric-field.js");
const sha = value => createHash("sha256").update(value).digest("hex");
const kernels = new Map([
    ["a97684394bbe65fb823c06918fdea557d027bb166f1c154e94cc59d5195fd1a0", "1fe8ebffd533269d62452c7ec92f0a6fc13eb150"],
    ["2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916", "dd5ee41355634869899bac67bb2fef242e67c3cf"]
]);
assert.ok(kernels.has(sha(bytes)), "Unrecognized LDC kernel");
assert.equal(sha(readFileSync(reader)), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const {ElectricField, rational, showFraction} = await import(pathToFileURL(reader));
const pairs = face.pairs.map(p => ({birth:p.birth.owners.map(BigInt), outlet:p.outlet.owners.map(BigInt),
    loads:p.precursor_loads, rank:p.rank}));
const links = pairs.flatMap(p => [p.birth, p.outlet]);
const home = new Map(links.flat().map(site => [site, 0]));
assert.equal(home.size, 9);
for (const {birth, loads} of pairs) {
    birth.forEach((owner, i) => home.set(owner, loads[i] === 2 ? 6 : 0));
}
const q = stock => kernel.electric_charge_thirds(stock);
const pointer = stock => ({load: stock === 0 ? 0 : stock === 6 ? 2 : 1, charge_thirds: q(stock)});
const weakCount = stock => [0, 0, 0, 0, 1, 1, 2][stock];

function run(branches, requested, operation) {
    const stocks = new Map(home);
    // These six meters record changes from their prepared readings. No absolute field is used.
    const field = new ElectricField(links);
    function book(what, [a,b], branch = 0) {
        const r = field.compare(kernel, what, stocks, a, b, branch);
        assert.deepEqual(r.peer, rational(-r.outward.n, r.outward.d));
        assert.equal(r.term.changeThirds, q(r.term.left) - q(r.before[0]));
        assert.equal(weakCount(r.term.left) + weakCount(r.term.right),
                     weakCount(r.before[0]) + weakCount(r.before[1]));
        for (const [site, stock] of stocks) {
            assert.deepEqual(field.enclosed([site]), rational(q(stock)-q(home.get(site))));
        }
        return r;
    }
    const snapshot = () => [Array.from(stocks.values()), links.map(([a,b]) => showFraction(field.read(a,b)))];
    for (const [i, p] of pairs.entries()) {
        const r = book("repair", p.birth, branches[i]);
        assert.equal(Math.abs(r.term.amplitudeHalves), 1);
        assert.deepEqual([r.term.left,r.term.right].sort(), [4,5]);
    }
    // Use the recorded sibling to load the requested stock at the same endpoint on every copy.
    if (requested) {
        for (const [i, p] of pairs.entries()) {
            if (stocks.get(p.birth[0]) !== requested[i]) book("exchange", p.birth);
        }
    }
    const loaded = snapshot();
    const records = pairs.map(({outlet}) => {
        const peerBefore = field.read(outlet[1], outlet[0]);
        const r = book(operation, outlet);
        assert.equal(peerBefore.d, 1n);
        assert.equal(r.peer.d, 1n);
        return {receiver:pointer(stocks.get(outlet[1])), sender:pointer(stocks.get(outlet[0])),
                outward_change_thirds:r.term.changeThirds, peer_change_thirds:Number(r.peer.n-peerBefore.n)};
    });
    for (const {outlet:[a,b]} of pairs) book(operation, [b,a]);
    assert.deepEqual(snapshot(), loaded);
    return records;
}

const settings = [
    ["three_lowers", [5,5,5], "exchange"],
    ["three_neutral_siblings", [4,4,4], "exchange"],
    ["all_withheld", [5,5,5], "withhold"],
    ...pairs.map((_, i) => ["neutral_at_" + i, pairs.map((_, j) => i === j ? 4 : 5), "exchange"])
];
const columns = Array.from({length:64}, (_, n) => [Math.floor(n/16), Math.floor(n/4)%4, n%4]);
const unselected = {};
for (const branches of columns) {
    const readings = run(branches, null, "exchange");
    assert.ok(readings.every(r => r.receiver.load === 1 && r.receiver.charge_thirds === r.peer_change_thirds));
    const charges = readings.map(r => r.receiver.charge_thirds).join(",");
    unselected[charges] = (unselected[charges] ?? 0) + 1;
}
assert.equal(Object.keys(unselected).length, 8);
assert.ok(Object.values(unselected).every(count => count === 8));
const panels = [];
for (const [setting, requested, operation] of settings) {
    let first;
    for (const branches of columns) {
        const records = run(branches, requested, operation);
        if (first) assert.deepEqual(records, first);
        first = records;
    }
    for (const [i, record] of first.entries()) {
        const delivered = operation === "exchange" ? requested[i] : 0;
        assert.deepEqual(record.receiver, pointer(delivered));
        assert.equal(record.peer_change_thirds, q(delivered));
    }
    panels.push({setting, equally_weighted_birth_columns:64, terminal_records:first, inverse_restored:true});
}

// On a second, fully enrolled face, try carrying one birth product through all three marks.
const turn = face.marked_turn;
const rotated = [...turn.rim.slice(turn.birth_edge), ...turn.rim.slice(0, turn.birth_edge)];
const rim = rotated.map(edge => BigInt(edge.owners[0]));
const adj = rim.map((site,i) => [site,rim[(i+1)%6]]);
const park = turn.parking_gateway.owners.map(BigInt);
assert.equal(park[0], rim[1]);
assert.ok(!rim.includes(park[1]));
const turnLinks = [...adj,park];
const turnSites = [...rim,park[1]];
function route(branch, requestedStock, steps) {
    const field = new ElectricField(turnLinks);
    const initial = new Map(turnSites.map(site => [site,0]));
    turn.precursor_loads.forEach((load,i) => initial.set(rim[i],load === 2 ? 6 : 0));
    const stocks = new Map(initial);
    function book(operation, a, b, outcome=0) {
        const r = field.compare(kernel,operation,stocks,a,b,outcome);
        assert.deepEqual(r.peer,rational(-r.outward.n,r.outward.d));
        for (const [site,stock] of stocks) {
            assert.deepEqual(field.enclosed([site]), rational(q(stock)-q(initial.get(site))));
        }
    }
    book("repair",rim[0],rim[1],branch);
    if (stocks.get(rim[0]) !== requestedStock) book("exchange",rim[0],rim[1]);
    book("exchange",...park);
    const contents = () => [turnSites.map(site => stocks.get(site)), turnLinks.map(([a,b]) => showFraction(field.read(a,b)))];
    const loaded = contents();
    const before = adj.map(([a,b]) => field.read(a,b).n);
    const path = Array.from({length:Math.abs(steps)+1}, (_,i) => rim[(6+Math.sign(steps)*i)%6]);
    for (let i=1; i<path.length; i++) book("exchange",path[i-1],path[i]);
    const arrival = {receiving_owner:Number(path.at(-1)), holder:pointer(stocks.get(path.at(-1))),
        oriented_rim_changes_thirds:adj.map(([a,b],i) => Number(field.read(a,b).n-before[i]))};
    for (let i=path.length-1; i>0; i--) book("exchange",path[i],path[i-1]);
    assert.deepEqual(contents(),loaded);
    return arrival;
}
const turnPanels = [];
for (const stock of [5,4]) {
    let first;
    for (let branch=0; branch<4; branch++) {
        const forward = route(branch,stock,2), backward = route(branch,stock,-4), full = route(branch,stock,6);
        assert.equal(forward.receiving_owner,backward.receiving_owner);
        assert.equal(full.receiving_owner,Number(rim[0]));
        for (const r of [forward,backward,full]) assert.deepEqual(r.holder,pointer(stock));
        const difference = forward.oriented_rim_changes_thirds.map((x,i) => x-backward.oriented_rim_changes_thirds[i]);
        assert.deepEqual(difference,full.oriented_rim_changes_thirds);
        assert.ok(difference.every(x => x === -q(stock)));
        const readings = {forward_two_hops:forward, backward_four_hops:backward, full_turn:full,
            same_arrival_route_difference_thirds:difference, inverses_restored:true};
        if (first) assert.deepEqual(readings,first);
        first = readings;
    }
    turnPanels.push(first);
}
console.log(JSON.stringify({collider_revision:kernels.get(sha(bytes)), wasm_sha256:sha(bytes),
    electric_reader_sha256:sha(readFileSync(reader)),
    unselected_receiver_charge_thirds_branch_counts:unselected, panels, turn_panels:turnPanels}));
