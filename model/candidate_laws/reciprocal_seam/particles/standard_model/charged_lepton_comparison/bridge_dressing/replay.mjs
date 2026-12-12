// Book the original weak histories onto six leaves. Every step carries its own signed link.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const setup = JSON.parse(readFileSync(0,"utf8"));
const {chain,tips,parents,colours,tree,edges,schedule,words} = setup;
const root = resolve(process.argv[2],"docs/LSS");
const reader = resolve(root,"electric-field.js");
const binary = readFileSync(resolve(root,"engine/lss.wasm"));
const {ElectricField,rational,materialTerms} = await import(pathToFileURL(reader).href);
const wasm = (await WebAssembly.instantiate(binary)).instance.exports;
const sha = data => createHash("sha256").update(data).digest("hex");
const q = s=>wasm.electric_charge_thirds(s);
const graph = new Map([...new Set(edges.flat())].map(x=>[x,[]]));
for (const [a,b] of tree) {
    graph.get(a).push(b);
    graph.get(b).push(a);
}
function find(x,y,last) {
    if (x===y) return [];
    for (const v of graph.get(x)) {
        if (v===last) continue;
        const rest=find(v,y,x);
        if (rest) return [[x,v],...rest];
    }
}
function transpose(a,b) {
    const route = find(a,b);
    return [...route,...route.slice(0,-1).reverse()];
}
const loading = chain.flatMap((x,i)=>transpose(x,tips[i]));
const pairs = [];
for (let i=0;i<6;i++) for (let j=i+1;j<6;j++) pairs.push([i,j]);
const exchange = pairs.map(([i,j])=>[
    ...transpose(tips[i],tips[j]),...transpose(parents[i],parents[j])]);
function mirror(w) {
    const out = [0,1].filter(i=>!w.includes(i));
    const into = w.filter(i=>i>=2 && i<5);
    assert.equal(out.length,into.length);
    return out.flatMap((x,i)=>transpose(parents[x],parents[into[i]]));
}
function prepare(weak,which,stored) {
    const stocks=new Map([...graph.keys()].map(x=>[BigInt(x),0]));
    colours.forEach((x,i)=>stocks.set(BigInt(x),1+i%3));
    parents.forEach((x,i)=>stocks.set(BigInt(x),which.includes(i)?6:0));
    chain.forEach((x,i)=>stocks.set(BigInt(x),stored?4:weak[i]));
    tips.forEach((x,i)=>stocks.set(BigInt(x),stored?weak[i]:4));
    const field=new ElectricField(edges);
    const work=new Map([...stocks].map(([x,s])=>[Number(x),q(s)]));
    for (const [a,b] of [...tree].reverse()) {
        field.write(b,a,rational(work.get(b)));
        work.set(a,work.get(a)+work.get(b));
    }
    assert.equal(work.get(chain[2]),0);
    return {stocks,field};
}
const letters=w=>tips.map((_,i)=>w.includes(i)?4:5);
const source=[0,1,5];
const charged=words.filter(w=>w.includes(5));
const cut=[...tips.slice(0,5),...colours.slice(0,6)];
const broad=[...tips.slice(0,5),...parents.slice(0,5),...colours.slice(0,12)];
let gates=0;
function apply({stocks,field},path) {
    for (const [x,y] of path) {
        const r=field.compare(wasm,"exchange",stocks,x,y,0);
        assert.equal(r.term.amplitudeHalves,2);
        assert.deepEqual(r.outward,rational(-r.peer.n,r.peer.d));
        gates++;
    }
}
function check(a,b) {
    assert.deepEqual(a.stocks,b.stocks);
    assert.deepEqual(a.field.seams,b.field.seams);
}
const launch=[];
for (const single of [0,2,4]) {
    const first=[0,6,0,6,0];
    first[single]=5;
    let ranks;
    const branches={};
    for (let k=0;k<16;k++) {
        const start=prepare(first,source,false);
        const {stocks,field}=start;
        const strict=[], coins=[];
        let sign=1;
        for (const [rank,x,y] of schedule) {
            const terms=materialTerms(wasm,"repair",stocks.get(BigInt(x)),stocks.get(BigInt(y)));
            const branch=terms.length===4 ? (k>>(2*strict.length))&3 : 0;
            const {term}=field.compare(wasm,"repair",stocks,x,y,branch);
            if (terms.length===4) {
                strict.push(rank);
                coins.push(term.coin);
                sign*=term.amplitudeHalves;
            } else assert.equal(term.amplitudeHalves,2);
        }
        assert.equal(strict.length,2);
        if (ranks) assert.deepEqual(strict,ranks);
        ranks=strict;
        const actual=chain.map(x=>stocks.get(BigInt(x)));
        const index=charged.findIndex(w=>actual.every((s,i)=>s===letters(w)[i]));
        assert.ok(index>=0);
        check(start,prepare(letters(charged[index]),source,false));
        apply(start,loading);
        check(start,prepare(letters(charged[index]),source,true));
        const address=coins.join("");
        branches[address]??=Array(10).fill(0);
        assert.equal(branches[address][index],0);
        branches[address][index]=sign;
    }
    assert.equal(Object.keys(branches).length,4);
    for (const v of Object.values(branches)) assert.deepEqual(v,branches["00"]);
    launch.push({single,strict_ranks:ranks,conditional_amplitudes_times_two:branches["00"]});
}
function sums({field}) {
    return tips.map((t,i)=>Number(field.enclosed([t,parents[i]]).n));
}
const flags=[];
for (const word of charged) {
    const readings=[];
    for (const choice of charged) {
        const stage=prepare(letters(word),source,true);
        const arm=mirror(choice);
        apply(stage,arm);
        check(stage,prepare(letters(word),choice,true));
        readings.push(Number(sums(stage).every(x=>x===-3)));
        apply(stage,arm.slice().reverse());
        check(stage,prepare(letters(word),source,true));
    }
    flags.push(readings);
}
const transmissions=[];
const protectedFields=[],unprotectedFields=[];
const flux=field=>edges.map(([x,y])=>{
    const f=field.read(x,y);
    assert.equal(f.d,1n);
    return Number(f.n);
});
const id=w=>words.findIndex(v=>v.every((x,k)=>w[k]===x));
for (const w of words) {
    const prepared=prepare(letters(w),w,true);
    assert.ok(sums(prepared).every(x=>x===-3));
    const {field,stocks}=prepared;
    for (const [x,s] of stocks) assert.deepEqual(field.enclosed([x]),rational(q(s)));
    const exposed=w.includes(5)?-3:0;
    assert.deepEqual(field.enclosed(cut),rational(exposed));
    assert.deepEqual(field.enclosed(broad),rational(-3));
    assert.equal(q(stocks.get(BigInt(tips[5]))),-3-exposed);
    assert.deepEqual(field.enclosed([tips[5],parents[5]]),rational(-3));
    protectedFields.push(flux(field));
    unprotectedFields.push(flux(prepare(letters(w),source,true).field));
    for (const [,x,y] of schedule) {
        const {term}=field.compare(wasm,"repair",stocks,x,y,0);
        assert.deepEqual([term.amplitudeHalves,term.changeThirds],[2,0]);
    }
    check(prepared,prepare(letters(w),w,true));
    const row=[];
    for (const [p,route] of exchange.entries()) {
        const [i,j]=pairs[p];
        const changed=w.map(x=>x===i?j:x===j?i:x).sort();
        apply(prepared,route);
        check(prepared,prepare(letters(changed),changed,true));
        row.push(id(changed));
        apply(prepared,route.slice().reverse());
        check(prepared,prepare(letters(w),w,true));
    }
    transmissions.push(row);
}
const guardFailures=[];
// An empty leaf can activate its parent. With its other neighbours held
// singly occupied, every branch of this changed preparation must fire.
for (let i=0;i<6;i++) {
    const w=words.find(k=>k.includes(i));
    const candidate=prepare(letters(w),w,true);
    candidate.stocks.set(BigInt(tips[i]),0);
    const strict=[];
    for (const [rank,x,y] of schedule) {
        const {term}=candidate.field.compare(wasm,"repair",candidate.stocks,x,y,0);
        if (term.collar!==null) strict.push(rank);
    }
    assert.equal(strict.length,1);
    guardFailures.push(strict[0]);
}
console.log(JSON.stringify({wasm:sha(binary),reader:sha(readFileSync(reader)),gates,
    loading_length:loading.length,arms:charged.map(w=>mirror(w).length),
    paired_exchange_lengths:exchange.map(q=>q.length), launch,flags,
    protectedFields,unprotectedFields,transmissions,guardFailures}));
