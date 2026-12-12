// Replay the allowed words on the native links. The two charge clicks, not an
// odd-parity filter, select the neutral companions. Both routing arms are kept.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {closeSync, openSync, readFileSync, readSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [collider,run] = process.argv.slice(2);
assert.ok(collider && run, "Pass the Collider root and mounted run directory.");
const digest = bytes => createHash("sha256").update(bytes).digest("hex");
const manifest = readFileSync(resolve(run, "manifest.json"));
assert.equal(digest(manifest), "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac");
const wasm = readFileSync(resolve(collider, "docs/LSS/engine/lss.wasm"));
const engine = (await WebAssembly.instantiate(wasm)).instance.exports;
const reader = resolve(collider, "docs/LSS/electric-field.js");
const {ElectricField, materialTerms, rational} = await import(pathToFileURL(reader).href);
const charge = Array.from({length:7}, (_,i) => engine.electric_charge_thirds(i));
assert.deepEqual(charge, [0,1,1,1,0,-3,-3]);

const core = [1557804866,1557804353,1557804867,1557804878,1557804355,1557804364];
const [H,A,B,C,D,E] = core;
const [M,N,Z,X,F,W] = [1557804865,1557804876,1557804358,1557804367,1557804864,1557804352];
const sources = [[H,B],[A,D],[Z,E],[M,N]];
const pairs = [[H,A],[H,B],[H,C],[A,D],[A,E]];
// The branches carry one or two positive thirds after compensating the outer
// donors. No record on a parked edge is erased or folded into an active hand.
const spare = 1557804873;
const plus = [1557804674,1557804870,1557804879,1557804672,
              1557804875,1557804354,1557806144,
              1557804365,1557804872,1557804359,1557804356,1557804357];
const edges = [...pairs,[B,F],[B,M],[M,N],[D,W],[E,X],[E,Z],
    [M,plus[0]],[N,plus[1]],[N,plus[2]],[F,plus[3]],
    [C,spare],[spare,plus[4]],[D,plus[5]],[plus[3],plus[6]],
    [X,plus[7]],[plus[4],plus[8]],
    [Z,plus[9]],[plus[9],plus[10]],[plus[9],plus[11]]];
const sites = [...new Set(edges.flat())];
assert.equal(sites.length,edges.length+1);

const files = new Map();
function row(name,width,index) {
    if (!files.has(name)) files.set(name,openSync(resolve(run,"material",name),"r"));
    const buffer = Buffer.alloc(width);
    assert.equal(readSync(files.get(name),buffer,0,width,index*width),width);
    return buffer;
}
function indexOf(key) {
    let lo = 0, hi = JSON.parse(manifest).owners;
    while (lo < hi) {
        const middle = Math.floor((lo+hi)/2);
        if (Number(row("keys.u64",8,middle).readBigUInt64LE()) < key) lo = middle+1;
        else hi = middle;
    }
    assert.equal(Number(row("keys.u64",8,lo).readBigUInt64LE()),key);
    assert.equal(row("core-mask.u8",1,lo)[0],1);
    return lo;
}
const indices = new Map(sites.map(x => [x,indexOf(x)]));
function receipt([a,b]) {
    const i = indices.get(a), j = indices.get(b);
    const peer = row("neighbors.u32",12,i);
    const k = [0,1,2].find(s => peer.readUInt32LE(s*4) === j);
    assert.notEqual(k,undefined);
    const l = row("reverse.u8",3,i)[k];
    assert.equal(row("neighbors.u32",12,j).readUInt32LE(l*4),i);
    assert.equal(row("reverse.u8",3,j)[l],k);
    const left = row("rows.u8",48,i), right = row("rows.u8",48,j);
    assert.ok((left[7] & (1<<k)) && (right[7] & (1<<l)));
    const rank = left.readUInt16LE(8+2*k);
    assert.equal(rank,right.readUInt16LE(8+2*l));
    const outward = row("electric.i8",8,i).readInt8(k);
    assert.notEqual(outward,-128);
    assert.equal(outward+row("electric.i8",8,j).readInt8(l),0);
    return [a,b,rank,left[4+k],right[4+l],outward];
}
const enrolled = edges.map(receipt), births = sources.map(receipt);
const closingLink = receipt([F,W]);
assert.deepEqual(births.map(r => r[2]), [18,39,10,5]);
for (const file of files.values()) closeSync(file);

const neighbors = new Map(sites.map(x => [x, []]));
for (const [a,b] of edges) {
    neighbors.get(a).push(b);
    neighbors.get(b).push(a);
}
function open() {
    const stocks = new Map(sites.map(x => [BigInt(x),0]));
    plus.forEach((x,i) => stocks.set(BigInt(x),1+(i%3)));
    for (const [a,b,,left,right] of births) {
        assert.equal(left>>4,1);
        assert.equal(right>>4,1);
        assert.equal((left&3)+(right&3),2);
        stocks.set(BigInt((left&3) === 2 ? a : b),6);
    }
    const field = new ElectricField(edges);
    function subtree(site,parent) {
        let q = charge[stocks.get(BigInt(site))];
        for (const child of neighbors.get(site)) if (child !== parent) q += subtree(child,site);
        if (parent !== null) field.write(site,parent,rational(q));
        return q;
    }
    assert.equal(subtree(H,null),0);
    return {stocks,field};
}
function snapshot({stocks,field}) {
    for (const [x,s] of stocks) assert.deepEqual(field.enclosed([x]),rational(charge[s]));
    return {core:core.map(x => stocks.get(BigInt(x))), arms: pairs.map(([a,b]) => Number(field.read(a,b).n)),
            stocks:sites.map(x => stocks.get(BigInt(x))), flux:edges.map(([a,b]) => Number(field.read(a,b).n))};
}
function moves(state, word) {
    for (const [a,b] of word) {
        const t = state.field.compare(engine,"exchange",state.stocks,a,b,0);
        assert.equal(t.term.amplitudeHalves,2);
        assert.equal(t.term.collar,null);
        assert.equal(t.outward.n,-t.peer.n);
    }
}
function form(coinH,coinA,coinE,coinB,first,second) {
    const state = open();
    // H and A are the two hub locations. Donors E and M are independently
    // heralded lowers. Branches in each neutral preparation keep a common coin.
    let sign = 1;
    const conditions = [[coinH,H,first],[coinA,A,second],[coinE,E,true],[coinB,M,true]];
    for (const [i,[a,b]] of sources.entries()) {
        const [coin,where,lower] = conditions[i];
        const terms = materialTerms(engine,"repair",state.stocks.get(BigInt(a)),state.stocks.get(BigInt(b)));
        assert.equal(terms.length,4);
        assert.ok(terms.some(t => t.changeThirds === births[i][5]));
        const j = terms.findIndex(t => t.coin === coin && (a === where ? t.left : t.right) === (lower ? 5 : 4));
        const t = state.field.compare(engine,"repair",state.stocks,a,b,j);
        assert.equal(Math.abs(t.term.amplitudeHalves),1);
        sign *= t.term.amplitudeHalves;
    }
    moves(state,[[E,X],[H,C],[A,E]]);
    const input = snapshot(state);
    // The common positive arm of a controlled choice of swaps is followed by
    // two local charge clicks. These are the only two branches with a click
    // at each hub. The alternative simultaneous analog opening is in measure.py.
    moves(state,[[H,first ? C : B],[A,second ? E : D]]);
    const clicks = snapshot(state);
    assert.equal(clicks.core[0],5);
    assert.equal(clicks.core[1],5);
    moves(state, [[H,B],[B,F],[H,B],[A,D],[D,W],[A,D],[B,H]]);
    const reserve = snapshot(state);
    moves(state,[[A,E],[E,X],[A,E],[M,B]]);
    const loaded = snapshot(state);
    assert.deepEqual(loaded.core.slice(1,3),[5,5]);
    return {sign,input,clicks,reserve,loaded};
}

const paths = [], allCoins = [];
for (let i=0; i<16; i++) {
    const cases = [];
    for (const first of [false,true]) for (const second of [false,true]) {
        const r = form(i&1,(i>>1)&1,(i>>2)&1,(i>>3)&1,first,second);
        cases.push(r);
        if (i === 0) paths.push(r);
    }
    const signs = cases.map(r => r.sign*cases[0].sign);
    assert.deepEqual(signs,[1,-1,-1,1]);
    allCoins.push(signs);
    for (const point of ["clicks","reserve","loaded"]) {
        for (const r of cases) {
            assert.deepEqual(r[point].flux,cases[0][point].flux);
            for (const [j,x] of sites.entries()) {
                if (!core.includes(x)) assert.equal(r[point].stocks[j],cases[0][point].stocks[j]);
            }
        }
    }
}
const exchange = [[H,A],[H,C],[H,B],[H,A],[H,C],[H,B]];
const secondExchange = [[H,B],[A,D],[H,A],[A,E],[A,D],[H,A],[A,E],[H,B]];
function validatePath(path, initial) {
    const state = open();
    sites.forEach((x,j) => state.stocks.set(BigInt(x),initial.stocks[j]));
    edges.forEach(([a,b],j) => state.field.write(a,b,rational(initial.flux[j])));
    for (const [a,b] of path) {
        const left = state.stocks.get(BigInt(a)), right = state.stocks.get(BigInt(b));
        assert.notEqual(left === 5,right === 5);
        moves(state,[[a,b]]);
    }
    const out = snapshot(state);
    assert.deepEqual(out.flux,initial.flux);
    return out.core;
}
const trajectories = paths.map(r => ({
    source:r.input.core,source_arms:r.input.arms,clicks:r.clicks.core,
    neutral_reserve:r.reserve.core,loaded:r.loaded.core,
    hub_H_exchange:validatePath(exchange,r.loaded),
    hub_A_exchange:validatePath(secondExchange,r.loaded)
}));
const readings = {
    release:"20261203-electric-seams-v1",run:JSON.parse(manifest).run,
    manifest_sha256:digest(manifest),wasm_sha256:digest(wasm),reader_sha256:digest(readFileSync(reader)),
    core_H_A_B_C_D_E:core,sites,positive_stocks:plus,spare,
    edges_rank_receipts_outward:enrolled,births,closing_link:closingLink,opening:snapshot(open()),
    armed:paths[0].loaded,trajectories,signs_by_collar:allCoins,
    route_H:exchange,route_A:secondExchange,
    clock:"Booked whole exchanges with the independent face clock parked.",
    conditioning:"Two lower donor clicks. The two bright route flags and the two negative hub clicks are additional conditions on a fresh replica."
};
process.stdout.write(JSON.stringify(readings,null,2)+"\n");
