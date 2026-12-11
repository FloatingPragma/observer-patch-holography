// Sharp source, static compensators and the two live recoil gateways.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const fixture = JSON.parse(readFileSync(process.argv[2], "utf8"));
const root = resolve(process.argv[3], "docs/LSS");
const wasm = readFileSync(resolve(root, "engine/lss.wasm"));
const fieldFile = resolve(root, "electric-field.js");
const sha = x => createHash("sha256").update(x).digest("hex");
assert.equal(sha(wasm), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(sha(readFileSync(fieldFile)), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const k = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, materialTerms, rational, showFraction} = await import(pathToFileURL(fieldFile));
const owners = fixture.rim.map(BigInt), [s,b,c] = owners;
const parking = BigInt(fixture.parked);
const links = [...owners.map((v,i)=>[v,owners[(i+1)%6]]),[b,parking]];
const charge = x => k.electric_charge_thirds(x);
const complete = [];
for (let branch=0;branch<4;branch++) {
    const home = new Map([...owners.map((o,i)=>[o,[0,6,0,1,2,3][i]]),[parking,0]]);
    const field = new ElectricField(links,[],owners.map((o,i)=>[o,owners[(i+1)%6],rational([3,-3,-3,-1,1,3][i],2)]));
    const check = () => {
        for (const [site,stock] of home)
            assert.deepEqual(field.enclosed([site]),rational(charge(stock)));
    };
    const snapshot = () => [Array.from(home.values()),links.map(([a,b])=>showFraction(field.read(a,b)))];
    const exchange = (left,right) => {
        const term = field.compare(k,"exchange",home,left,right,0).term;
        assert.equal(term.amplitudeHalves,2);
        assert.equal(term.coin,null);
        check();
    };
    check();
    const birth = field.compare(k,"repair",home,s,b,branch).term;
    assert.equal(Math.abs(birth.amplitudeHalves),1);
    check();
    if(home.get(s)!==5) exchange(s,b);
    exchange(b,parking);
    assert.equal(home.get(parking),4);
    const initial = snapshot(), readings = [];
    for(const [i,target] of [s,b,c].entries()){
        if(i>0) exchange(owners[i-1],target);
        assert.equal(home.get(target),5);
        assert.equal(Array.from(home.values()).filter(v=>v===5).length,1);
        const numerators = links.map(([u,v])=>{
            const f = field.read(u,v);
            assert.equal((2n*f.n)%f.d,0n);
            return Number(2n*f.n/f.d);
        });
        readings.push({owner:Number(target),charge_thirds:charge(home.get(target)),
            twice_fluxes:numerators,four_times_sum_flux_squared:numerators.reduce((a,x)=>a+x*x,0)});
    }
    assert.ok(readings.every(x=>x.four_times_sum_flux_squared===readings[0].four_times_sum_flux_squared));
    assert.deepEqual(readings.map(x=>x.twice_fluxes.slice(0,2)),[[-3,-3],[3,-3],[3,3]]);
    exchange(c,b);
    exchange(b,s);
    assert.deepEqual(snapshot(),initial);
    complete.push(readings);
}
assert.ok(complete.every(x=>JSON.stringify(x)===JSON.stringify(complete[0])));
// The 12 addresses at a given owner share this field word. Only a crossing
// of an occupied portal changes either working cut in the logical guide.
for (const [a,b] of [[0,0],[5,0],[0,5]]) {
    const [term] = materialTerms(k,"exchange",a,b);
    assert.equal(term.amplitudeHalves,2);
    assert.deepEqual([term.left,term.right],[b,a]);
    assert.equal(term.changeThirds,charge(b)-charge(a));
}
console.log(JSON.stringify({kernel_sha256:sha(wasm),field_reader_sha256:sha(readFileSync(fieldFile)),
    branches_checked:complete.length,all_inverses_restored:true,readings:complete[0]}));
