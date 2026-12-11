// Calibrate the charged two-body chamber on every native exchange and strict column.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const fixture = JSON.parse(readFileSync(process.argv[2],"utf8"));
const root = resolve(process.argv[3],"docs/LSS");
const binary = readFileSync(resolve(root,"engine/lss.wasm"));
const meter = resolve(root,"electric-field.js");
const hash = s => createHash("sha256").update(s).digest("hex");
assert.equal(hash(binary),"2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(hash(readFileSync(meter)),"6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {ElectricField,rational,showFraction} = await import(pathToFileURL(meter));
const q = s => kernel.electric_charge_thirds(s);
const rim = fixture.rim.map(BigInt);
const leaves = fixture.external_supports.map(e=>BigInt(e.owners[1]));
const all = [...rim,...leaves];
const edges = [...rim.map((v,i)=>[v,rim[(i+1)%6]]), ...leaves.map((v,i)=>[rim[2*i],v])];

function apparatus(labels, values) {
    const stocks = new Map(all.map((v,i)=>[v,labels[i]]));
    const field = new ElectricField(edges,[],edges.map(([a,b],j)=>{
        const [n,d="1"] = String(values[j]).split("/");
        return [a,b,rational(n,d)];
    }));
    function check() {
        for(const a of all) assert.deepEqual(field.enclosed([a]),rational(q(stocks.get(a))));
    }
    function record() {
        return {labels:all.map(v=>stocks.get(v)),field:edges.map(([a,b])=>showFraction(field.read(a,b)))};
    }
    function book(op,i,j,outcome=0) {
        const row=field.compare(kernel,op,stocks,rim[i],rim[j],outcome);
        assert.equal(row.term.changeThirds,q(row.term.left)-q(row.before[0]));
        assert.deepEqual(row.peer,rational(-row.outward.n,row.outward.d));
        if(op==="exchange") {
            assert.equal(row.term.amplitudeHalves,2);
            assert.equal(row.term.coin,null);
        }
        check();
        return row.term;
    }
    check();
    return {record,book};
}
const from = record => apparatus(record.labels,record.field);
const id = record => 6*record.labels.indexOf(5)+record.labels.indexOf(4);

function acquire(turn) {
    // This divergence-free origin minimizes the six squared fields at fixed exterior
    // supports and a double at owner 1. The three colours occupy separate outer leaves.
    const start = apparatus([0,6,0,0,0,0,1,2,3],["3/2","-3/2","-1/2","-1/2","1/2","1/2",-1,-1,-1]);
    const initial = start.record();
    let moving=1;
    if(turn!==0) for(let j=0;j<6;j++) {
        const next=(moving+turn+6)%6;
        start.book("exchange",moving,next);
        moving=next;
    }
    const pre = start.record();
    assert.deepEqual(initial.labels,pre.labels);
    let first;
    const formations=[];
    for(const {index,precursor_loads} of fixture.births) {
        const parent = from(pre);
        const destination=index+precursor_loads.indexOf(2);
        let i=1;
        while(i!==destination) {
            const next=i+Math.sign(destination-i);
            parent.book("exchange",i,next);
            i=next;
        }
        const branches=[];
        for(let k=0;k<4;k++) {
            const trial=from(parent.record());
            const term=trial.book("repair",index,index+1,k);
            const state=trial.record();
            if (!first) first=state;
            branches.push({word:id(state),charge_thirds:state.labels.slice(0,6).map(q).reduce((x,y)=>x+y),
                           amplitude_halves:term.amplitudeHalves,coin:term.coin,collar:term.collar,field:state.field});
        }
        formations.push({index,parent:parent.record(),branches});
    }
    const seen = new Map([[id(first),first]]);
    const queue=[first], transitions={};
    for(let n=0;n<queue.length;n++) {
        const state=queue[n];
        transitions[id(state)]=[];
        for(let edge=0;edge<5;edge++) {
            const dial=from(state);
            dial.book("exchange",edge,edge+1);
            const out=dial.record(), code=id(out);
            assert.equal(out.labels.slice(0,6).map(q).reduce((a,b)=>a+b),-3);
            if(seen.has(code)) assert.deepEqual(out,seen.get(code));
            else { seen.set(code,out); queue.push(out); }
            transitions[id(state)].push(code);
            dial.book("exchange",edge+1,edge);
            assert.deepEqual(dial.record(),state);
        }
    }
    assert.equal(seen.size,30);
    for(const source of formations) for(const branch of source.branches) {
        assert.equal(branch.charge_thirds,-3);
        assert.deepEqual(branch.field,seen.get(branch.word).field);
    }
    const fields = rim.map((_,l)=>{
        const same=[...seen.values()].filter(s=>s.labels[l]===5);
        assert.equal(same.length,5);
        assert.ok(same.every(s=>JSON.stringify(s.field)===JSON.stringify(same[0].field)));
        return same[0].field;
    });
    const parents=rim.map((_,destination)=>{
        const dial=from(pre);
        let i=1;
        while(i!==destination) {
            const next=i+Math.sign(destination-i);
            dial.book("exchange",i,next);
            i=next;
        }
        const record=dial.record();
        assert.equal(record.labels.indexOf(6),destination);
        assert.deepEqual(record.field,fields[destination]);
        return record;
    });
    const parentTransitions=parents.map(parent=>Array.from({length:5},(_,i)=>{
        const dial=from(parent);
        dial.book("exchange",i,i+1);
        const next=dial.record();
        const index=next.labels.indexOf(6);
        assert.deepEqual(next,parents[index]);
        dial.book("exchange",i+1,i);
        assert.deepEqual(dial.record(),parent);
        return index;
    }));
    return {turn,precursor:pre,formations,fields_by_lower:fields,transitions,parent_transitions:parentTransitions};
}
console.log(JSON.stringify({kernel_sha256:hash(binary),meter_sha256:hash(readFileSync(meter)),
    manifest_sha256:fixture.manifest_sha256,panels:[0,1,-1].map(acquire)},null,2));
