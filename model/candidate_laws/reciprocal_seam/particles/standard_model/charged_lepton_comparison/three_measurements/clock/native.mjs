// Authenticate the observed contacts; replay the new two-arm routes on fresh sharp copies.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {closeSync,openSync,readFileSync,readSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [collider,run] = process.argv.slice(2);
assert.ok(collider && run, "Pass the Collider checkout and the mounted Level 202 run directory");
const law = new URL("../../../../../",import.meta.url);
const sha = x=>createHash("sha256").update(x).digest("hex");
const chartBytes = readFileSync(new URL("openwave/row_30/collective-wiring.json",law));
const chart = JSON.parse(chartBytes);
const old = JSON.parse(readFileSync(new URL("openwave/row_02/electron_weighing/free_scale/words.json",law)));
const manifestBytes=readFileSync(resolve(run,"manifest.json"));
const manifest = sha(manifestBytes);
assert.equal(manifest,"c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac");
assert.equal(old.manifest_sha256,manifest);
assert.equal(sha(chartBytes),old.wiring_sha256);
const [a,b] = old.source_owners, ring=chart.faces[1], A=ring[0], B=ring[3];
const firstColour=old.colour_owners[0];
const refs=[[1557806863,1557806861],[1557806905,1557806858]];
const pairs=seq=>seq.slice(1).map((v,i)=>[seq[i],v]);
const rim=pairs([...ring,A]);

function row(file,width,offset) {
    const fd=openSync(resolve(run,"material",file),"r"), out=Buffer.alloc(width);
    try { assert.equal(readSync(fd,out,0,width,width*offset),width); } finally {closeSync(fd);}
    return out;
}
function ownerIndex(key) {
    let lo=0, hi=JSON.parse(manifestBytes).owners;
    while(lo<hi) {
        const mid=Math.floor((lo+hi)/2), v=Number(row("keys.u64",8,mid).readBigUInt64LE());
        if(v<key) lo=mid+1;
        else hi=mid;
    }
    assert.equal(Number(row("keys.u64",8,lo).readBigUInt64LE()),key);
    return lo;
}
for(const edge of chart.edges) {
    const {archiveRows:[i,j],slot_a:s,slot_b:t}=edge;
    for (const [u,v,slot,back,key,port,receipt] of [
        [i,j,s,t,edge.a,edge.port_a,edge.receipts[0]], [j,i,t,s,edge.b,edge.port_b,edge.receipts[1]]
    ]) {
        assert.equal(Number(row("keys.u64",8,u).readBigUInt64LE()),key);
        assert.equal(row("core-mask.u8",1,u)[0],1);
        assert.equal(row("neighbors.u32",12,u).readUInt32LE(4*slot),v);
        assert.equal(row("reverse.u8",3,u)[slot],back);
        assert.equal(row("ports.u8",3,u)[slot],port);
        const stock=row("rows.u8",48,u);
        assert.equal(stock[4+slot],receipt);
        assert.equal(stock.readUInt16LE(8+2*slot),edge.rank);
        assert.ok(row("electric.i8",8,u).readInt8(slot) === (u===i?edge.outward:-edge.outward));
    }
}
assert.equal(chart.source.rank,49);
const root=resolve(collider,"docs/LSS");
const bytes=readFileSync(resolve(root,"engine/lss.wasm")),js=resolve(root,"electric-field.js");
assert.equal(sha(bytes),"2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(sha(readFileSync(js)),old.reader_sha256);
const kernel=(await WebAssembly.instantiate(bytes)).instance.exports;
const {ElectricField,rational,showFraction}=await import(pathToFileURL(js).href);
const decode=s=>rational(...String(s).split("/").map(BigInt));

function replica() {
    const stocks=new Map(old.sites.map((x,i)=>[BigInt(x),old.initial.stocks[i]]));
    const field=new ElectricField(old.edges,chart.faces,old.edges.map(([x,y],i)=>[x,y,decode(old.initial.field[i])]));
    function gauss() {
        for(const [owner,code] of stocks)
            assert.deepEqual(field.enclosed([owner]),rational(kernel.electric_charge_thirds(code)));
    }
    function book(op,x,y,branch=0) {
        const result=field.compare(kernel,op,stocks,x,y,branch);
        assert.deepEqual(result.outward,rational(-result.peer.n,result.peer.d));
        if(op==="exchange") assert.equal(result.term.amplitudeHalves,2);
        gauss();
        return result;
    }
    function fieldTwice(x,y) {
        const e=field.read(x,y);
        assert.equal((2n*e.n)%e.d,0n);
        return Number(2n*e.n/e.d);
    }
    const stocksAt=()=>Array.from(stocks.values());
    const word=()=>JSON.stringify([stocksAt(),old.edges.map(([x,y])=>fieldTwice(x,y))]);
    const energy144=()=>old.edges.reduce((w,[x,y])=>w+fieldTwice(x,y)**2,0);
    const move=(x,y)=>book("exchange",x,y);
    function tour(home,w) {
        const n=ring.indexOf(home);
        for(let j=0;j<6*Math.abs(w);j++){
            const i=n+Math.sign(w)*j, k=i+Math.sign(w);
            move(ring[(i%6+6)%6],ring[(k%6+6)%6]);
        }
    }
    gauss();
    return {stocks,field,book,fieldTwice,word,energy144,move,tour,stocksAt};
}
function prepare(tag,coil,branch) {
    const st=replica();
    const write=st.book("repair",a,b,branch).term;
    assert.equal(Math.abs(write.amplitudeHalves),1);
    if(st.stocks.get(BigInt(b))!==tag) st.move(a,b);
    st.move(b,A);
    assert.equal(st.stocks.get(BigInt(A)),tag);
    if(coil) {
        st.move(A,b);
        st.move(firstColour,B);
        const before=st.stocksAt();
        st.tour(B,coil);
        assert.deepEqual(st.stocksAt(),before);
        st.move(B,firstColour);
        st.move(b,A);
    }
    return st;
}
const cases=[];
for(const tag of [5,4]) for(const coil of [-1,0,1]) {
    const baseline=prepare(tag,coil,0);
    for(let branch=1;branch<4;branch++) assert.equal(prepare(tag,coil,branch).word(),baseline.word());
    const twice=rim.map(([x,y])=>baseline.fieldTwice(x,y));
    assert.ok(twice.reduce((s,v)=>s+v,0) === -12*coil);
    const rates=[];
    for(const w of [-1,0,1]){
        const st=prepare(tag,coil,0);
        st.tour(A,w);
        const held=st.energy144(),outFields=rim.map(([x,y])=>st.fieldTwice(x,y));
        assert.deepEqual(st.stocksAt(),baseline.stocksAt());
        assert.deepEqual(outFields,twice.map(v=>v+(tag===5?6*w:0)));
        st.move(A,b);
        assert.equal(st.stocks.get(BigInt(b)),tag);
        const away=st.energy144();
        const receiver=old.edges.filter(e=>e.includes(b)).map(([x,y])=>
            st.fieldTwice(b,x===b?y:x));
        st.move(b,A);
        st.tour(A,-w);
        assert.equal(st.word(),baseline.word());
        rates.push({w,energy144:held,away144:away,rim_twice:outFields,
                    away_stock:tag,away_incident_outward_twice:receiver});
    }
    assert.ok(rates.every(r=>JSON.stringify(r.away_incident_outward_twice)===
                            JSON.stringify(rates[1].away_incident_outward_twice)));
    const local=[];
    for (const direction of [-1,1]) {
        const st=prepare(tag,coil,0);
        for(let k=0;k<=36;k++) {
            const n=direction*k, i=(n%6+6)%6, next=((n+direction)%6+6)%6;
            assert.equal(st.stocks.get(BigInt(ring[i])),tag);
            if(k||direction===1) local.push([n,st.energy144()]);
            if(k<36) st.move(ring[i],ring[next]);
        }
    }
    cases.push({tag,coil,initial_rim_twice:twice,echo:rates,walking_energies144:local.sort((a,b)=>a[0]-b[0])});
}
// Sharp calibration for the two neutral timer bonds, separate from the signal.
const timerRecords=[];
for(const [x,y] of refs) {
    assert.ok(old.edges.some(e=>e.includes(x)&&e.includes(y)));
    const i=ownerIndex(x),j=ownerIndex(y),nn=row("neighbors.u32",12,i);
    const s=[0,1,2].find(k=>nn.readUInt32LE(4*k)===j);
    const t=row("reverse.u8",3,i)[s];
    assert.equal(row("neighbors.u32",12,j).readUInt32LE(t*4),i);
    assert.equal(row("reverse.u8",3,j)[t],s);
    const u=row("rows.u8",48,i),v=row("rows.u8",48,j);
    assert.notEqual(u[4+s],255);
    assert.notEqual(v[4+t],255);
    assert.equal(u.readUInt16LE(8+2*s),v.readUInt16LE(8+2*t));
    timerRecords.push({owners:[x,y],rows:[i,j],slots:[s,t],rank:u.readUInt16LE(8+2*s)});
    const st=replica();
    st.stocks.set(BigInt(x),4);
    const initial=st.word();
    st.move(x,y);
    assert.equal(st.stocks.get(BigInt(y)),4);
    st.move(y,x);
    assert.equal(st.word(),initial);
}
console.log(JSON.stringify({release:"20261203-electric-seams-v1",manifest_sha256:manifest,
    wiring_sha256:sha(chartBytes),kernel_sha256:sha(bytes),checked_chart_seams:chart.edges.length,
    strict_owners:[a,b],strict_rank:chart.source.rank,ring,colour:firstColour,clocks:timerRecords,cases},null,2));
