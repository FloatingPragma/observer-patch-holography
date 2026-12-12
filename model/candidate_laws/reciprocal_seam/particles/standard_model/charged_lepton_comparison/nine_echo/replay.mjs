// Full signed transfers and charge comparisons on the 16 selected pendant trees.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const {source,home,clusters,colours,tips,parents,tree,edges,schedule,permutations,words} =
    JSON.parse(readFileSync(0,"utf8"));
const root=resolve(process.argv[2],"docs/LSS");
const reader=resolve(root,"electric-field.js");
const binary=readFileSync(resolve(root,"engine/lss.wasm"));
const {ElectricField,rational,materialTerms}=await import(pathToFileURL(reader).href);
const wasm=(await WebAssembly.instantiate(binary)).instance.exports;
const sha=data=>createHash("sha256").update(data).digest("hex");
const q=s=>wasm.electric_charge_thirds(s);
const upstream=new Map(tree.map(([x,y])=>[y,x]));
const owners=[home,...upstream.keys()];
const read=(stocks,x)=>stocks.get(BigInt(x));
const put=(stocks,x,s)=>stocks.set(BigInt(x),s);
const pair=(x,y)=>[Math.min(x,y),Math.max(x,y)].join("_");
const allLinks=clusters.flatMap(({chain})=>chain.slice(1).map((y,i)=>[chain[i],y]));
const focus=new Set(allLinks.map(e=>pair(...e)));
const other=edges.filter(e=>!focus.has(pair(...e)));
const finger=field=>other.map(([x,y])=>Number(field.read(x,y).n));
const flux=field=>allLinks.map(([x,y])=>{
    const v=field.read(x,y);
    assert.equal(v.d,1n);
    return Number(v.n);
});
const positions=words.map(w=>w.join(""));
const code=(stocks,sites)=>sites.map((x,i)=>read(stocks,x)===4?i:"").join("");
let swaps=0;
function route(x,y) {
    const a=[x],b=[y];
    while (a.at(-1)!==home) a.push(upstream.get(a.at(-1)));
    while (b.at(-1)!==home) b.push(upstream.get(b.at(-1)));
    let common;
    while (a.length && b.length && a.at(-1)===b.at(-1)) {
        common=a.pop();
        b.pop();
    }
    const vertices=[...a,common,...b.reverse()];
    const out=vertices.slice(1).map((t,i)=>[vertices[i],t]);
    return [...out,...out.slice(0,-1).reverse()];
}
function apply({stocks,field},paths) {
    for (const [x,y] of paths) {
        const r=field.compare(wasm,"exchange",stocks,x,y,0);
        assert.equal(r.term.amplitudeHalves,2);
        assert.equal(r.outward.n,-r.peer.n);
        assert.equal(r.outward.d,r.peer.d);
        swaps++;
    }
}
function make(stocks) {
    const field=new ElectricField(edges);
    const charge=new Map(owners.map(x=>[x,q(read(stocks,x))]));
    for (const [x,y] of tree.slice().reverse()) {
        const v=charge.get(y);
        field.write(y,x,rational(v));
        charge.set(x,charge.get(x)+v);
    }
    assert.equal(charge.get(home),0);
    return {stocks,field};
}
function compare(state,expected) {
    assert.deepEqual(state.stocks,expected.stocks);
    assert.deepEqual(state.field.seams,expected.field.seams);
}
function blank() {
    const stocks=new Map(owners.map(x=>[BigInt(x),4]));
    colours.forEach((x,i)=>put(stocks,x,1+i%3));
    parents.slice(0,5).forEach(x=>put(stocks,x,6));
    for (const {kind,chain} of clusters) {
        if (kind==="main") continue;
        put(stocks,chain[0],6);
        if (kind==="pair") put(stocks,chain[1],6);
    }
    assert.equal([...stocks.values()].filter(q=>q===6).length,20);
    return stocks;
}
function prepare(word,delivered) {
    const stocks=blank();
    (delivered?tips:source).forEach((x,i)=>put(stocks,x,word.includes(i)?4:5));
    return make(stocks);
}
// A charge comparison selects a permutation, returned coherently at readout.
// Both the physical and reference stocks move only by full exchanges.
function matching(word) {
    const outgoing=parents.slice(0,5).filter((_,i)=>!word.includes(i));
    const incoming=parents.slice(5).filter((_,i)=>word.includes(i+5));
    assert.equal(outgoing.length,incoming.length);
    const out=outgoing.flatMap((x,i)=>route(x,incoming[i]));
    const paired=out.length;
    const lower=i=>i>=0?!word.includes(i):word.includes(-1-i);
    for (const {kind,params,chain} of clusters) {
        if (kind==="main") continue;
        if (lower(params[0])) out.push(...route(chain[0],chain.at(kind==="pair"?-2:-1)));
        if (kind==="pair" && lower(params[1])) out.push(...route(chain[1],chain.at(-1)));
    }
    return {out,paired};
}
let quiet=0;
for(let i=0;i<7;i++) for(let j=0;j<7;j++) {
    const [t]=materialTerms(wasm,"exchange",i,j);
    assert.deepEqual([t.left,t.right,t.amplitudeHalves,t.changeThirds],[j,i,2,q(j)-q(i)]);
    if (!i || !j) continue;
    const column=materialTerms(wasm,"repair",i,j);
    assert.equal(column.length,1);
    const r=column[0];
    assert.deepEqual([r.left,r.right,r.amplitudeHalves,r.changeThirds],[i,j,2,0]);
    quiet++;
}
const signed={};
let strictRanks;
for (let n=0;n<256;n++) {
    const stocks=blank();
    source.forEach((x,i)=>put(stocks,x,[6,0,0,6,5,6,0,0,6][i]));
    const {field}=make(stocks);
    let sign=1;
    const ranks=[],coins=[];
    for(const [rank,x,y] of schedule) {
        const terms=materialTerms(wasm,"repair",read(stocks,x),read(stocks,y));
        const branch=terms.length===4?(n>>(2*ranks.length))&3:0;
        const {term}=field.compare(wasm,"repair",stocks,x,y,branch);
        if(terms.length===4) {
            ranks.push(rank);
            coins.push(term.coin);
            sign*=term.amplitudeHalves;
        } else assert.equal(term.amplitudeHalves,2);
    }
    assert.equal(ranks.length,4);
    strictRanks??=ranks;
    assert.deepEqual(ranks,strictRanks);
    const id=code(stocks,source)+"9";
    const word=words[positions.indexOf(id)];
    compare({stocks,field},prepare(word,false));
    const token=coins.join("");
    signed[token]??={};
    assert.equal(signed[token][id],undefined);
    signed[token][id]=sign;
}
assert.equal(Object.keys(signed).length,16);
const signs=signed["0000"];
for(const entry of Object.values(signed))assert.deepEqual(entry,signs);

// Verify all five source arms, including their signs, after delivery.
const delivery=source.flatMap((x,i)=>route(x,tips[i]));
const arms=[];
for (const permutation of permutations) {
    const moves=[],at=[0,1,2,3,4,5,6,7,8];
    for(let i=0;i<9;i++) {
        const j=at.indexOf(i);
        const k=permutation[i];
        if (k===j)continue;
        moves.push(...route(source[j],source[k]));
        [at[j],at[k]]=[at[k],at[j]];
    }
    const image={};
    for (const [key,sign] of Object.entries(signs)) {
        const original=words[positions.indexOf(key)];
        const initial=prepare(original,false);
        apply(initial,moves);
        const result=code(initial.stocks,source)+"9";
        assert.equal(result,original.map(i=>i===9?9:permutation[i]).sort().join(""));
        apply(initial,delivery);
        const word=words[positions.indexOf(result)];
        compare(initial,prepare(word,true));
        image[result]=sign;
    }
    arms.push({transpositions:moves.length,image});
}
const measured=[];
const routes=[[0,1],[2,3],[5,6],[7,8],...Array.from({length:9},(_,i)=>[i,9])];
const examples=routes.map(()=>new Set());
const tests=routes.map(([i,j])=>route(tips[i],tips[j]));
const cut=[...tips.slice(0,9),...colours.slice(0,12)];
const broad=[...tips.slice(0,9),...parents.slice(0,9),...colours.slice(0,24)];
const adjust=clusters[2].chain;
const slide=[[adjust[3],adjust[4]],[adjust[4],adjust[5]]];
let common;
for (const [n,w] of words.entries()) {
    const state=prepare(w,true);
    const {stocks,field}=state;
    const {out:load,paired}=matching(w);
    apply(state,load.slice(0,paired));
    const withoutAux=flux(field).reduce((a,x)=>a+x*x,0);
    common??=finger(field);
    assert.deepEqual(finger(field),common);
    apply(state,load.slice(paired));
    assert.equal(code(stocks,tips),positions[n]);
    assert.ok([...stocks.values()].every(v=>v!==0));
    assert.ok(parents.every((p,i)=>read(stocks,p)===(w.includes(i)?6:4)));
    assert.deepEqual(field.enclosed(cut),rational(w.includes(9)?-3:0));
    assert.deepEqual(field.enclosed([tips[9]]),rational(w.includes(9)?0:-3));
    assert.deepEqual(field.enclosed(broad),rational(-3));
    assert.deepEqual(field.enclosed([tips[9],parents[9]]),rational(-3));
    const main=flux(field);
    assert.deepEqual(finger(field),common);
    apply(state,slide);
    assert.deepEqual(finger(field),common);
    const shifted=flux(field);
    apply(state,slide.slice().reverse());
    assert.deepEqual(flux(field),main);
    apply(state,load.slice().reverse());
    compare(state,prepare(w,true));
    measured.push({steps:load.length,flux:main,withoutAux,slide:shifted.reduce((a,x)=>a+x*x,0)});
    // For every analyser path sample every endpoint letter pair. All
    // other interiors follow by the exact exchange column check above.
    for (const [j,[a,b]] of routes.entries()) {
        const pair=String(read(stocks,tips[a]))+read(stocks,tips[b]);
        if (examples[j].has(pair))continue;
        examples[j].add(pair);
        apply(state,tests[j]);
        const changed=w.map(i=>i===a?b:i===b?a:i).sort();
        compare(state,prepare(changed,true));
        apply(state,tests[j].slice().reverse());
        compare(state,prepare(w,true));
    }
}
assert.ok(examples.every(v=>v.size===4));
console.log(JSON.stringify({reader:sha(readFileSync(reader)),wasm:sha(binary),swaps,
    quiet,strictRanks,arms,delivery:delivery.length,routes,testLengths:tests.map(p=>p.length),
    sharpExamples:examples.map(v=>v.size),common,measured}));
