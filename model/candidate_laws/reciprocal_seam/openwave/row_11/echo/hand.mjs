// Replay booked exchanges with the Collider. Input is the verified echo receipt.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [ldc,tours] = process.argv.slice(2);
const d = JSON.parse(readFileSync(tours));
const root = resolve(ldc,"docs/LSS");
const reader = resolve(root,"electric-field.js");
const kernel = readFileSync(resolve(root,"engine/lss.wasm"));
const sha = bytes => createHash("sha256").update(bytes).digest("hex");
assert.equal(sha(kernel),d.kernel_sha256);
assert.equal(sha(readFileSync(reader)),d.reader_sha256);
const k = (await WebAssembly.instantiate(kernel)).instance.exports;
const {ElectricField,rational} = await import(pathToFileURL(reader));
const q = x => k.electric_charge_thirds(x);
const ids = d.owners.map(BigInt);
const links = d.links.map(([i,j])=>[ids[i],ids[j]]);
let exchanges = 0;
function run(w,word) {
    const f = new ElectricField(links,[],links.map(([a,b],j)=>[a,b,rational(w.field[j])]));
    const s = new Map(ids.map((a,i)=>[a,w.stocks[i]]));
    for(const [a,b] of word) {
        const r = f.compare(k,"exchange",s,ids[a],ids[b],0);
        assert.deepEqual(r.peer,rational(-r.outward.n,r.outward.d));
        assert.equal(r.term.amplitudeHalves,2);
        assert.equal(r.term.changeThirds,q(r.term.left)-q(r.before[0]));
        exchanges++;
    }
    for(const i of ids) assert.deepEqual(f.enclosed([i]),rational(q(s.get(i))));
    return {stocks:ids.map(a=>s.get(a)),field:links.map(([a,b])=>{
        const e=f.read(a,b);
        assert.equal(e.d,1n);
        return Number(e.n);
    })};
}
function exchange(i,j) {
    const p=Array.from({length:j-i},(_,a)=>[i+a,i+a+1]);
    return p.concat(p.slice(0,-1).toReversed());
}
// One word across the six launches. Compare each holder with the parked
// sibling at 9 using the same rim tour and restore the two approach paths.
const around = [[0,1],[1,2],[2,3],[3,4],[4,5],[5,0],[4,5],[3,4],[2,3],[1,2]];
const loop = Array.from({length:6},(_,j)=>{
    const open=[...exchange(0,j),[1,9]];
    return [...open,...around,...open.toReversed()];
}).flat();
const arms={};
for(const name of ["charged","neutral"]) {
    const rows=d.checks[name];
    const sources=rows.map(r=>r.base);
    const received=sources.map(w=>run(w,d.words.deliver));
    for(let j=0;j<3;j++)
        assert.deepEqual(received[j],rows[(j+2)%3].after_cycle_and_delivery);
    const six=sources.concat(received);
    const shifts=[];
    for(const [i,w] of six.entries()) {
        const diff=run(w,loop);
        assert.deepEqual(diff.stocks,w.stocks);
        const a=diff.field.map((x,j)=>x-w.field[j]);
        assert.deepEqual(a,d.links.map((_,j)=>j<6?(name==="charged"?3:-18):0));
        shifts.push(a);
        assert.deepEqual(run(diff,loop.toReversed()),w);
        assert.deepEqual(run(w,loop.toReversed()).field,w.field.map((x,j)=>x-a[j]));
        // Check each regional exchange prior to a coherent comparison.
        for(const m of [0,1]) for(const [u,v] of [[0,1],[1,2],[0,2]]) {
            const j=u+3*m,l=v+3*m;
            assert.deepEqual(run(w,exchange(2*u+m,2*v+m)),six[i===j?l:i===l?j:i]);
        }
        for(const [j,link] of d.words.deliver.entries())
            assert.deepEqual(run(w,[link]),six[i%3===j?(i+3)%6:i]);
    }
    arms[name]={fields:six.map(w=>w.field),loop:shifts[0]};
}
console.log(JSON.stringify({arms,exchanges,wordLength:loop.length}));
