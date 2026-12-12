// Check every matrix column on the three occupied lowers and three uppers.
// The centre probe exchanges with an endpoint and restores intermediate sites.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {createHash} from "node:crypto";

const {sites, tree, references, chain, probe, attachment, loops, halo} = JSON.parse(readFileSync(0,"utf8"));
const ldc = resolve(process.argv[2],"docs/LSS");
const binary = readFileSync(resolve(ldc,"engine/lss.wasm"));
const {ElectricField,rational} = await import(pathToFileURL(resolve(ldc,"electric-field.js")));
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const packet = [...chain,probe];
const cuts = [...chain,...references.slice(0,6)];
const graph = new Map(sites.map(x => [x,[]]));
for (const [a,b] of tree) {
    graph.get(a).push(b);
    graph.get(b).push(a);
}
const edges = new Map();
for (const [x,y] of tree) edges.set([Math.min(x,y),Math.max(x,y)].join(","),[x,y]);
const cycles = loops.map((path,i) => {
    const route = [chain[i],...path];
    assert.equal(route[0],route.at(-1));
    assert.equal(route[1],chain[i+1]);
    const steps = route.slice(1).map((x,k) => [route[k],x]);
    for (const [x,y] of steps) edges.set([Math.min(x,y),Math.max(x,y)].join(","),[x,y]);
    return steps;
});

function prepare(word) {
    const stocks = new Map([...sites,...loops.flat()].map(x=>[BigInt(x),0]));
    halo.forEach(x=>stocks.set(BigInt(x),4));
    references.forEach((x,i)=>stocks.set(BigInt(x),1+i%3));
    packet.forEach((x,i)=>stocks.set(BigInt(x),word[i]));
    const field = new ElectricField([...edges.values()]);
    function add(site,parent) {
        let q = kernel.electric_charge_thirds(stocks.get(BigInt(site)));
        for (const next of graph.get(site)) if (next !== parent) q += add(next,site);
        if (parent !== undefined) field.write(site,parent,rational(q));
        return q;
    }
    assert.equal(add(chain[2]),0);
    // The same four calibrated circulations as the charged energy comparison.
    for (const [j,loop] of cycles.entries()) for (const [a,b] of loop) {
        const old = field.read(a,b);
        const offset = [-3,3,-3,-3][j];
        field.write(a,b,rational(2n*old.n+BigInt(offset)*old.d,2n*old.d));
    }
    for (const [x,stock] of stocks) {
        assert.deepEqual(field.enclosed([x]),rational(kernel.electric_charge_thirds(stock)));
    }
    return {stocks,field};
}
function transposition(from,to) {
    const route = [[probe,chain[attachment]]];
    for (let i=from; i!==to; i+=Math.sign(to-from))
        route.push([chain[i],chain[i+Math.sign(to-from)]]);
    return route.concat(route.slice(0,-1).reverse());
}

const arms = chain.map((_,j)=>transposition(attachment,j));
const columns = [];
for (let bits=0;bits<64;bits++) {
    const word = packet.map((_,i)=>4+((bits>>i)&1));
    if (word.filter(x=>x===5).length !== 3) continue;
    const outputs = [];
    for (const arm of arms) {
        const {stocks,field} = prepare(word);
        const before = field.enclosed(cuts);
        assert.deepEqual(before,rational(word[5]===4?-3:0));
        for (const [a,b] of arm) {
            const r = field.compare(kernel,"exchange",stocks,a,b,0);
            assert.equal(r.term.amplitudeHalves,2);
            assert.deepEqual(r.peer,rational(-r.outward.n,r.outward.d));
        }
        const after = packet.map(x=>stocks.get(BigInt(x)));
        assert.deepEqual(field.enclosed(cuts),rational(after[5]===4?-3:0));
        assert.deepEqual({stocks,field},prepare(after));
        outputs.push(after);
    }
    const {field} = prepare(word);
    const twicePathFlux = chain.slice(1).map((x,j) => {
        const f = field.read(chain[j],x);
        assert.equal((2n*f.n)%f.d,0n);
        return Number(2n*f.n/f.d);
    });
    columns.push({word,outputs,twicePathFlux});
}
assert.equal(columns.length,20);
console.log(JSON.stringify({wasm:createHash("sha256").update(binary).digest("hex"),arms,columns}));
