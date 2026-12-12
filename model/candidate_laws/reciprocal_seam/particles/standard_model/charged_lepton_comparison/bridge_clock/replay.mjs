// Start from the camera's two possible fresh loadings, run every primary event,
// and compare both endpoints of every booked stock transfer on each sharp branch.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {createHash} from "node:crypto";

const {opening, edges, tree, schedule, central, leaves, routes, paths, copies, birthRanks} =
    JSON.parse(readFileSync(0,"utf8"));
const dir = resolve(process.argv[2],"docs/LSS");
const reader = resolve(dir,"electric-field.js");
const wasm = readFileSync(resolve(dir,"engine/lss.wasm"));
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField,rational,materialTerms} = await import(pathToFileURL(reader));
const q = code=>kernel.electric_charge_thirds(code);
const [H,P] = central;
const [A,B] = leaves;
let bookings=0, balanceChecks=0;
const digest=d=>createHash("sha256").update(d).digest("hex");

function prepared(stocks) {
    const field = new ElectricField(edges);
    const amount = new Map([...stocks].map(([x,t])=>[Number(x),q(t)]));
    for(const [parent,child] of [...tree].reverse()) {
        field.write(child,parent,rational(amount.get(child)));
        amount.set(parent,amount.get(parent)+amount.get(child));
    }
    assert.equal(amount.get(H),0);
    return field;
}

function check(stocks,field) {
    assert.deepEqual(field.seams,prepared(stocks).seams);
    for (const [x,t] of stocks)
        assert.deepEqual(field.enclosed([x]),rational(q(t)));
    balanceChecks++;
}

function apply(stocks,field,route) {
    for (const [a,b] of route) {
        const record=field.compare(kernel,"exchange",stocks,a,b,0);
        assert.equal(record.term.amplitudeHalves,2);
        assert.deepEqual(record.outward,rational(-record.peer.n,record.peer.d));
        bookings++;
    }
    check(stocks,field);
}

const branches=[];
for (let index=0; index<copies; index++) {
    const stocks = new Map(opening.map(([owner,stock])=>[BigInt(owner),stock]));
    const field=prepared(stocks);
    check(stocks,field);
    let sign=1;
    const ranks=[], coins=[];
    for (const [rank,a,b] of schedule) {
        const terms=materialTerms(kernel,"repair",stocks.get(BigInt(a)),stocks.get(BigInt(b)));
        const branch=terms.length===1?0:(index>>(2*ranks.length))&3;
        const {term}=field.compare(kernel,"repair",stocks,a,b,branch);
        if (terms.length===4) {
            sign*=term.amplitudeHalves;
            ranks.push(rank);
            coins.push([term.coin,term.collar]);
        } else assert.equal(term.amplitudeHalves,2);
    }
    assert.deepEqual(ranks,birthRanks);
    check(stocks,field);
    const settings={};
    for(const [name,keys] of Object.entries(routes)) {
        const word=keys.flatMap(key=>paths[key]);
        const terminal=new Map(stocks);
        const comparison=prepared(terminal);
        apply(terminal,comparison,word);
        const recorded = [...terminal].map(([i,t])=>[Number(i),t]);
        const levels=[H,P,A,B].map(x=>terminal.get(BigInt(x)));
        const read=(x,y)=>{
            const v=comparison.read(x,y);
            assert.equal(v.d,1n);
            return Number(v.n);
        };
        const flux=[read(H,P),read(A,H),read(B,H)];
        assert.deepEqual(flux,[q(levels[0])+q(levels[2])+q(levels[3]),q(levels[2]),q(levels[3])]);
        const fieldReadings=edges.map(([x,y])=>read(x,y));
        const cost=fieldReadings.reduce((s,t)=>s+t*t,0);
        // The odd receiver exchanges H and P at fixed leaf readings.
        const before=prepared(terminal);
        const charge=terminal.get(BigInt(H));
        apply(terminal,comparison,[[H,P]]);
        assert.equal(terminal.get(BigInt(P)),charge);
        apply(terminal,comparison,[[H,P]]);
        assert.deepEqual(comparison.seams,before.seams);
        settings[name]={levels,flux,cost,recorded,fieldReadings};
        apply(terminal,comparison,[...word].reverse());
        assert.deepEqual(terminal,stocks);
        assert.deepEqual(comparison.seams,field.seams);
    }
    branches.push({index,sign,ranks,coins,settings});
}
console.log(JSON.stringify({wasm:digest(wasm),reader:digest(readFileSync(reader)),
    bookings,balanceChecks,branches}));
