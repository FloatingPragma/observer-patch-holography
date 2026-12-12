// Six weak stations along a line of true bridges. The basic move interchanges
// neighbouring stocks, retaining the signed electric increment on the same link.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const {chain,line,reference,guard,leaf,tree,edges,schedule,words,transforms,terminal} = JSON.parse(readFileSync(0,"utf8"));
const dir = resolve(process.argv[2],"docs/LSS");
const reader=resolve(dir,"electric-field.js");
const wasmBytes=readFileSync(resolve(dir,"engine/lss.wasm"));
const sha = b=>createHash("sha256").update(b).digest("hex");
const wasm=(await WebAssembly.instantiate(wasmBytes)).instance.exports;
const {ElectricField,rational,materialTerms}=await import(pathToFileURL(reader).href);
const q=x=>wasm.electric_charge_thirds(x);
const graph=new Map([...new Set(edges.flat())].map(x=>[x,[]]));
for (const [a,b] of tree) {
    graph.get(a).push(b);
    graph.get(b).push(a);
}
function find(a,b,previous) {
    if (a===b) return [];
    for (const x of graph.get(a)) {
        if (x===previous) continue;
        const next=find(x,b,a);
        if (next) return [[a,x],...next];
    }
}
function swap(a,b) {
    const path=find(a,b);
    return [...path,...path.slice(0,-1).reverse()];
}
const delivery=chain.flatMap((x,i)=>swap(x,line[i]));
const letters=w=>line.map((_,i)=>w.includes(i)?4:5);
const charged=words.filter(w=>w.includes(5));
function prepare(weak, moved) {
    const stocks=new Map([...graph.keys()].map(x=>[BigInt(x),0]));
    reference.forEach((x,i)=>stocks.set(BigInt(x),1+i%3));
    stocks.set(BigInt(guard),4);
    chain.forEach((x,i)=>stocks.set(BigInt(x),moved?0:weak[i]));
    line.forEach((x,i)=>stocks.set(BigInt(x),moved?weak[i]:i===5?4:0));
    const field=new ElectricField(edges);
    const amount=new Map([...stocks].map(([x,s])=>[Number(x),q(s)]));
    for (const [a,b] of [...tree].reverse()) {
        field.write(b,a,rational(amount.get(b)));
        amount.set(a,amount.get(a)+amount.get(b));
    }
    assert.equal(amount.get(chain[2]),0);
    return {stocks,field};
}
let count=0;
function apply({stocks,field},route) {
    for (const [a,b] of route) {
        const r=field.compare(wasm,"exchange",stocks,a,b,0);
        assert.equal(r.term.amplitudeHalves,2);
        assert.deepEqual(r.outward,rational(-r.peer.n,r.peer.d));
        count++;
    }
}
function match(actual,expected) {
    assert.deepEqual(actual.stocks,expected.stocks);
    assert.deepEqual(actual.field.seams,expected.field.seams);
}
const launch=[];
for (const at of [0,2,4]) {
    const opening=[0,6,0,6,0];
    opening[at]=5;
    const signs={};
    let ranks;
    for (let k=0;k<16;k++) {
        const state=prepare(opening,false);
        const {field,stocks}=state;
        const strict=[],coins=[];
        let sign=1;
        for (const [rank,a,b] of schedule) {
            const terms=materialTerms(wasm,"repair",stocks.get(BigInt(a)),stocks.get(BigInt(b)));
            const branch=terms.length===4 ? (k>>(2*strict.length))&3 : 0;
            const {term}=field.compare(wasm,"repair",stocks,a,b,branch);
            if (terms.length===4) {
                coins.push(term.coin);
                strict.push(rank);
                sign*=term.amplitudeHalves;
            } else assert.equal(term.amplitudeHalves,2);
        }
        assert.equal(strict.length,2);
        if (ranks) assert.deepEqual(strict,ranks);
        ranks=strict;
        const j=charged.findIndex(w=>chain.every((x,i)=>stocks.get(BigInt(x))===letters(w)[i]));
        assert.ok(j>=0);
        match(state,prepare(letters(charged[j]),false));
        apply(state,delivery);
        match(state,prepare(letters(charged[j]),true));
        const key=coins.join("");
        signs[key]??=Array(10).fill(0);
        assert.equal(signs[key][j],0);
        signs[key][j]=sign;
    }
    assert.equal(Object.keys(signs).length,4);
    for (const v of Object.values(signs)) assert.deepEqual(v,signs["00"]);
    launch.push({single:at,strict_ranks:ranks,conditional_amplitudes_times_two:signs["00"]});
}
const moves=[];
let present=[0,1,2,3,4];
for (const target of [...transforms.slice(1),transforms[0],terminal]) {
    const route=[];
    for (let i=0;i<5;i++) {
        const j=present.indexOf(target[i]);
        if (i===j) continue;
        route.push(...swap(line[i],line[j]));
        [present[i],present[j]]=[present[j],present[i]];
    }
    assert.deepEqual(present,target);
    moves.push(route);
}
const last=moves.pop();
const index=({stocks})=>words.findIndex(w=>line.every((x,i)=>stocks.get(BigInt(x))===letters(w)[i]));
const cut=[...line.slice(0,5),...reference.slice(0,6)];
let other;
const blocks=[],probes=[],side=[],terminalMap=[];
for (const w of words) {
    const state=prepare(letters(w),true);
    const {stocks,field}=state;
    const distant=[...edges.filter(([a,b])=>!(line.includes(a)&&line.includes(b)))].map(([a,b])=>field.read(a,b));
    if (other) assert.deepEqual(distant,other);
    other=distant;
    for (const [x,s] of stocks) assert.deepEqual(field.enclosed([x]),rational(q(s)));
    assert.deepEqual(field.enclosed(cut),rational(w.includes(5)?-3:0));
    assert.deepEqual(field.enclosed([line[5]]),rational(w.includes(5)?0:-3));
    for (const [,a,b] of schedule) {
        const {term}=field.compare(wasm,"repair",stocks,a,b,0);
        assert.equal(term.changeThirds,0);
        assert.equal(term.amplitudeHalves,2);
    }
    const readings=[];
    for (const [n,route] of moves.entries()) {
        const pos=index(state);
        assert.notEqual(pos,-1);
        const placement=[...transforms[n].map(i=>letters(w)[i]),letters(w)[5]];
        assert.deepEqual(letters(words[pos]),placement);
        match(state,prepare(placement,true));
        const flux=line.slice(1).map((x,i)=>{
            const f=field.read(line[i],x);
            assert.equal(f.d,1n);
            return Number(f.n);
        });
        readings.push({pos,flux});
        apply(state,route);
    }
    match(state,prepare(letters(w),true));
    blocks.push(readings);
    apply(state,last);
    const target=index(state);
    assert.notEqual(target,-1);
    terminalMap.push(target);
    match(state,prepare(letters(words[target]),true));
    apply(state,last.slice().reverse());
    match(state,prepare(letters(w),true));
    const control=swap(reference[8],leaf);
    apply(state,control);
    assert.deepEqual(field.enclosed([leaf]),rational(1));
    const rows=[];
    for (const [n,route] of moves.entries()) {
        assert.equal(index(state),readings[n].pos);
        const flux=line.slice(1).map((x,i)=>{
            const f=field.read(line[i],x);
            assert.equal(f.d,1n);
            return Number(f.n);
        });
        assert.deepEqual(flux,readings[n].flux.map((v,i)=>v-Number(i===0)));
        rows.push(flux[0]);
        apply(state,route);
    }
    side.push(rows);
    apply(state,control.slice().reverse());
    match(state,prepare(letters(w),true));
    const exchanges=[];
    for (let i=0;i<5;i++) {
        const arm=swap(line[i],line[5]);
        apply(state,arm);
        const j=index(state);
        assert.notEqual(j,-1);
        match(state,prepare(letters(words[j]),true));
        exchanges.push(j);
        apply(state,arm.slice().reverse());
        match(state,prepare(letters(w),true));
    }
    probes.push(exchanges);
}
console.log(JSON.stringify({wasm:sha(wasmBytes),reader:sha(readFileSync(reader)),
    launch,delivery_gates:delivery.length,total_gates:count,cycle_gates:moves.map(w=>w.length),
    terminal_gates:last.length,blocks,probes,side,terminalMap}));
