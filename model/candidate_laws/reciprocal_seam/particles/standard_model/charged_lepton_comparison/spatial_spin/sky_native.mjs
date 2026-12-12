// Replay the charged seven-site comparison on every endpoint word. Interference
// is computed by the Python reader using the signed columns verified here.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const root = resolve(process.argv[2],"docs/LSS");
const read = path => readFileSync(resolve(root,path));
const sha = bytes => createHash("sha256").update(bytes).digest("hex");
const wasm = read("engine/lss.wasm"), camera = read("data/player-electric/row9.json");
const site = new Map(JSON.parse(camera).nodes.map(r => [r[0],r]));
const {ElectricField,materialTerms,rational} = await import(pathToFileURL(resolve(root,"electric-field.js")));
const engine = (await WebAssembly.instantiate(wasm)).instance.exports;
const config = JSON.parse(readFileSync(0,"utf8"));
const charge = x => engine.electric_charge_thirds(x);
const key = (a,b) => [Math.min(a,b),Math.max(a,b)].join(",");
const steps = path => path.slice(1).map((x,i)=>[path[i],x]);
const transpose = path => [...steps(path),...steps(path).slice(0,-1).reverse()];
function enrollment(a,b) {
    const x=site.get(a), y=site.get(b);
    const i=x[4].indexOf(b), j=y[4].indexOf(a);
    assert.equal(x[5][i],j);
    assert.equal(y[5][j],i);
    assert.ok(x[7][i]>0);
    assert.equal(x[7][i],y[7][j]);
    assert.equal(x[8][i]+y[8][j],0);
    return x[7][i];
}

function verify(layout) {
    const core = layout.core_H_Ai_Ao_Bi_Bo_Ci_Co;
    const hub = core[0];
    const donor=layout.fourth_pair;
    const refs=layout.nearest.positive_reference_paths.map(path=>path.at(-1));
    const active=[...core,...(donor ?? [])];
    const pins=[...core,...refs,...(donor ?? [])];
    assert.equal(new Set(pins).size,pins.length);
    const pairs=layout.ordered_core_edges.map(([i,j])=>[core[i],core[j]]);
    const links=new Map(), all=new Map(), schedule=new Map();
    const add=(a,b)=>{enrollment(a,b); links.set(key(a,b),[a,b]);};
    pairs.forEach(([a,b])=>add(a,b));
    for (const path of layout.nearest.positive_reference_paths)
        steps(path).forEach(([a,b])=>add(a,b));
    if (donor) steps([...layout.donor_path_from_hub,donor[1]]).forEach(([a,b])=>add(a,b));
    for (const x of active) {
        const row=site.get(x);
        for (const [i,y] of row[4].entries()) {
            if (!row[7][i]) continue;
            const rank=enrollment(x,y);
            schedule.set(key(x,y),[rank,Math.min(x,y),Math.max(x,y)]);
        }
    }
    const appointments=[...schedule.values()].sort(([r,a],[s,b])=>r-s || a-b);
    for (const [k,e] of links) all.set(k,e);
    for (const [,a,b] of appointments) all.set(key(a,b),[a,b]);
    const graph=new Map([...new Set([...all.values()].flat())].map(x=>[x,[]]));
    for (const [a,b] of links.values()) {
        graph.get(a).push(b);
        graph.get(b).push(a);
    }
    const find=(a,b,last)=>{
        if (a===b) return [a];
        for (const y of graph.get(a)) if (last!==y) {
            const path=find(y,b,a);
            if (path) return [a,...path];
        }
    };
    function fixture(codes,extra) {
        const stocks=new Map([...graph.keys()].map(x=>[BigInt(x),4]));
        refs.forEach((x,i)=>stocks.set(BigInt(x),1+i%3));
        core.forEach((x,i)=>stocks.set(BigInt(x),codes[i]));
        if (donor) donor.forEach((x,i)=>stocks.set(BigInt(x),extra[i]));
        const field=new ElectricField([...all.values()]);
        const seen=new Set();
        function visit(a,last) {
            assert.ok(!seen.has(a));
            seen.add(a);
            let q=charge(stocks.get(BigInt(a)));
            for (const x of graph.get(a)) if (x!==last) q+=visit(x,a);
            if (last!==undefined) field.write(a,last,rational(q));
            return q;
        }
        assert.equal(visit(hub),0);
        assert.equal(seen.size,links.size+1);
        for (const [x,s] of stocks) assert.deepEqual(field.enclosed([x]),rational(charge(s)));
        return {stocks,field};
    }
    const swap=(state,path)=>{
        for (const [a,b] of transpose(path)) {
            const t=state.field.compare(engine,"exchange",state.stocks,a,b,0);
            assert.equal(t.term.amplitudeHalves,2);
            assert.equal(t.peer.n,-t.outward.n);
        }
    };
    const expectedBirths=[1,3,5].map(i=>key(core[i],core[i+1]));
    if (donor) expectedBirths.push(key(...donor));
    const full=4**expectedBirths.length;
    const selected=new Map();
    for (let k=0;k<full;k++) {
        const state=fixture(layout.arm_preparation_before_donor,[6,0]);
        let index=k,sign=1;
        const chosen=[];
        for (const [,a,b] of appointments) {
            const terms=materialTerms(engine,"repair",state.stocks.get(BigInt(a)),state.stocks.get(BigInt(b)));
            const strict=terms.length===4;
            assert.equal(strict,expectedBirths.includes(key(a,b)));
            const t=state.field.compare(engine,"repair",state.stocks,a,b,strict ? index%4 : 0);
            if (strict) {
                chosen.push(t.term.coin);
                sign*=t.term.amplitudeHalves;
                index=Math.floor(index/4);
            }
        }
        assert.equal(index,0);
        if (donor) {
            if (state.stocks.get(BigInt(donor[0]))!==5) continue;
            swap(state,layout.donor_path_from_hub);
        }
        const word=core.map(x=>state.stocks.get(BigInt(x)));
        assert.equal(word[0],5);
        assert.deepEqual(state,fixture(word,[0,4]));
        const signs=selected.get(chosen.join("")) ?? {};
        signs[word.join("")]=sign;
        selected.set(chosen.join(""),signs);
    }
    for (const signs of selected.values()) {
        assert.equal(Object.keys(signs).length,8);
        const factors=new Set(Object.keys(signs).map(word=>
            signs[word]*[1,3,5].reduce((s,i)=>s*(word[i]==="5"?-1:1),1)));
        assert.equal(factors.size,1);
    }
    assert.equal(selected.size,2**expectedBirths.length);
    const swaps=[];
    let checks=0;
    for (let i=0;i<core.length;i++) for (let j=i+1;j<core.length;j++) {
        const path=find(core[i],core[j]);
        assert.ok(path.every(x=>core.includes(x)));
        const dest=[];
        for (const word of config.words) {
            const state=fixture(word,[0,4]);
            const cut=[...core,...refs.slice(0,9)];
            assert.deepEqual(state.field.enclosed(cut),rational(-3));
            swap(state,path);
            const result=core.map(x=>state.stocks.get(BigInt(x)));
            assert.deepEqual(state,fixture(result,[0,4]));
            assert.deepEqual(state.field.enclosed(cut),rational(-3));
            dest.push(result.join(""));
            checks++;
        }
        swaps.push([i,j,dest]);
    }
    return {hub,all_repairs_incident:appointments.length,full_branches:full,
        accepted_branches:selected.size*8,coin_groups:selected.size,cut_thirds:-3,
        endpoint_checks:checks,swaps};
}
console.log(JSON.stringify({wasm:sha(wasm),reader:sha(read("electric-field.js")),camera:sha(camera),
    layouts:config.layouts.map(verify)}));
