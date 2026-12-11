// Compare sharp calibration copies before inferring a coherent signal on the same word.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const data = JSON.parse(readFileSync(process.argv[2], "utf8"));
const root = resolve(process.argv[3], "docs/LSS");
const bytes = readFileSync(resolve(root, "engine/lss.wasm"));
const electric = resolve(root, "electric-field.js");
const sha = value => createHash("sha256").update(value).digest("hex");
assert.equal(sha(bytes), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(sha(readFileSync(electric)), "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel = (await WebAssembly.instantiate(bytes)).instance.exports;
const {ElectricField, rational, showFraction, materialTerms} = await import(pathToFileURL(electric));
const q = stock => kernel.electric_charge_thirds(stock);
const rim = data.rim.map(BigInt);
const [s,r] = rim, park = BigInt(data.parked);
const links = [...rim.map((v,i) => [v,rim[(i+1)%6]]), [r,park]];

function run(birth, moving, label) {
    // Compensate the double with three held colour thirds and add a divergence-free half winding.
    const initial = rim.map((v,i) => [v,rim[(i+1)%6],rational([3,-3,-1,1,3,3][i], 2)]);
    const field = new ElectricField(links, [], initial);
    const stocks = new Map([[s,0],[r,6],[rim[2],1],[rim[3],2],[rim[4],3],[rim[5],0],[park,0]]);
    const checkGauss = () => {
        for (const [site,stock] of stocks)
            assert.deepEqual(field.enclosed([site]), rational(q(stock)));
    };
    checkGauss();
    const recordedBirth = field.compare(kernel,"repair",stocks,s,r,birth);
    assert.equal(Math.abs(recordedBirth.term.amplitudeHalves),1);
    if (stocks.get(s) !== moving) field.compare(kernel,"exchange",stocks,s,r,0);
    field.compare(kernel,"exchange",stocks,r,park,0);
    assert.equal(stocks.get(s),moving);
    assert.equal(stocks.get(r),0);
    assert.equal(stocks.get(park), moving === 5 ? 4 : 5);
    checkGauss();
    const startField = showFraction(field.read(s,r));
    assert.equal(startField,moving===5 ? "-3/2" : "3/2");
    const sites = Array(24).fill(0);
    sites[data.source_frame[label]] = moving;
    const snapshot = () => JSON.stringify([sites, Array.from(stocks.values()), links.map(([a,b])=>showFraction(field.read(a,b)))]);
    const baseline = snapshot();
    const history = [];
    function contact(i,j,record) {
        let term;
        const a = i < 12 ? s : r, b = j < 12 ? s : r;
        if (a === b) {
            [term] = materialTerms(kernel,"exchange",sites[i],sites[j]);
        } else {
            const active = new Map([[a,sites[i]],[b,sites[j]]]);
            term = field.compare(kernel,"exchange",active,a,b,0).term;
            if (record) history.push(q(moving) === 0 ? 0 : Number(term.changeThirds)*(a===s ? 1 : -1));
        }
        assert.equal(term.amplitudeHalves,2);
        assert.equal(term.coin,null);
        [sites[i],sites[j]] = [term.left,term.right];
        assert.equal(sites.filter(v=>v===moving).length,1);
        stocks.set(s,sites.slice(0,12).includes(moving) ? moving : 0);
        stocks.set(r,sites.slice(12).includes(moving) ? moving : 0);
        const flux = field.read(s,r);
        assert.equal(4n*flux.n**2n,9n*flux.d**2n);
        checkGauss();
    }
    for (const [i,j] of data.contacts) contact(i,j,true);
    assert.equal(sites.indexOf(moving), 12+data.receiver_frame[label]);
    const arrived = links.map(([a,b])=>showFraction(field.read(a,b)));
    const endField = showFraction(field.read(s,r));
    assert.equal(endField,"3/2");
    for (const [i,j] of data.contacts.toReversed()) contact(i,j,false);
    assert.equal(snapshot(),baseline);
    return {received_port:data.receiver_frame[label],charge_thirds:q(moving),startField,endField,arrived,history};
}

const panels = {};
for (const [name,moving] of [["charged",5],["neutral",4]]) {
    const rows = Array.from({length:12}, (_,k)=>run(0,moving,k));
    for(let branch=1;branch<4;branch++)
        assert.deepEqual(Array.from({length:12}, (_,k)=>run(branch,moving,k)), rows);
    assert.ok(rows.every(x => JSON.stringify(x.arrived)===JSON.stringify(rows[0].arrived)));
    panels[name] = {
        received_ports:rows.map(x=>x.received_port), arrival_charge_thirds:rows[0].charge_thirds,
        source_outward_before_after:[rows[0].startField,rows[0].endField], final_field:rows[0].arrived,
        distinct_intermediate_gateway_current_records:new Set(rows.map(x=>JSON.stringify(x.history))).size,
        checked_birth_branches:4, all_inverse_words_restored:true, gateway_field_square_constant:true
    };
}
const codeCharge = Array.from({length:7},(_,stock)=>q(stock));
assert.deepEqual(codeCharge,[0,1,1,1,0,-3,-3]);
console.log(JSON.stringify({kernel_sha256:sha(bytes), electric_reader_sha256:sha(readFileSync(electric)),
    code_charge_thirds:codeCharge, contacts:data.contacts.length, sharp_trials:96, panels},null,2));
