// Run with Node 22+ and arguments LDC_ROOT, level202-r7904 and optionally --verify-files.
// Booked exchange words on freshly compensated replicas. The archive sets the
// contacts, the orientation, the strict source and its independent weak reading.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {closeSync, createReadStream, openSync, readFileSync, readSync, statSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [collider, run, option] = process.argv.slice(2);
assert.ok(collider && run && (!option || option === "--verify-files"));
const digest = bytes => createHash("sha256").update(bytes).digest("hex");
const manifest = readFileSync(resolve(run, "manifest.json"));
const manifest_sha256 = digest(manifest);
assert.equal(manifest_sha256, "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac");
const meta = JSON.parse(manifest);
assert.equal(meta.release, "20261203-electric-seams-v1");
assert.equal(meta.run, "level202-r7904");
const files = {};
async function source(name) {
    const path = resolve(run, "material", name);
    const ref = meta.files[meta.run + "/material/" + name];
    assert.equal(statSync(path).size, ref.bytes);
    files[name] = ref.sha256;
    if (option || name === "geometry.json") {
        const hash = createHash("sha256");
        for await (const bytes of createReadStream(path, {highWaterMark: 1 << 22})) hash.update(bytes);
        assert.equal(hash.digest("hex"), ref.sha256);
    }
    return path;
}
const geometry = JSON.parse(readFileSync(await source("geometry.json")));
const indices = [1686946,1687314,1687490,1687394,1686866,1686994,1686949,1686947,1687316,1687317];
const rows = {};
const joined = createHash("sha256");
for (const [name,width] of Object.entries({"keys.u64":8, "neighbors.u32":12, "reverse.u8":3, "ports.u8":3,
                                         "rows.u8":48, "core-mask.u8":1, "electric.i8":8})) {
    const fd = openSync(await source(name), "r");
    rows[name] = indices.map(i => {
        const record = Buffer.alloc(width);
        assert.equal(readSync(fd,record,0,width,i*width),width);
        joined.update(record);
        return record;
    });
    closeSync(fd);
}
const selected_bytes_sha256=joined.digest("hex");
assert.equal(selected_bytes_sha256,"913fd5e171127a182ddc5b8ee4e35ebf0ca7f3f74e0cc3c038b021a8583b12dc");
const owners = rows["keys.u64"].map(b => Number(b.readBigUInt64LE()));
assert.deepEqual(owners,[1365534112,1365534480,1365534656,1365534560,1365534032,1365534160,
                         1365534115,1365534113,1365534482,1365534483]);
assert.ok(rows["core-mask.u8"].every(x=>x[0]===1));
const A = [0,1,2,3,4,5], B = [0,6,7,8,9,1], launch = [0,2,4];
const edges = ring => ring.map((a,i)=>[a,ring[(i+1)%ring.length]]);
const native = rows["rows.u8"], electric = rows["electric.i8"];
function inspect(ring) {
    const slots=edges(ring).map(([i,j])=>{
        const s=[0,1,2].find(t=>rows["neighbors.u32"][i].readUInt32LE(4*t)===indices[j]);
        assert.ok(s!==undefined);
        const t=rows["reverse.u8"][i][s];
        assert.ok(t<3);
        assert.equal(rows["neighbors.u32"][j].readUInt32LE(4*t),indices[i]);
        assert.equal(rows["reverse.u8"][j][t],s);
        const q=electric[i].readInt8(s);
        assert.equal(q+electric[j].readInt8(t),0); // Excludes refused (-128) seams.
        const rank=native[i].readUInt16LE(8+2*s);
        assert.equal(rank,native[j].readUInt16LE(8+2*t));
        return {edge:[i,j],slots:[s,t],ports:[rows["ports.u8"][i][s],rows["ports.u8"][j][t]],
                rank,archive_thirds:q};
    });
    slots.forEach((e,i)=>assert.equal((e.slots[1]+1)%3,slots[(i+1)%ring.length].slots[0]));
    const id=Math.min(...slots.map(x=>3*owners[x.edge[0]]+x.slots[0]));
    return {id,owners:ring.map(i=>owners[i]),contacts:slots};
}
const aFace=inspect(A), bFace=inspect(B);
assert.equal(aFace.id,4096602096);
assert.equal(bFace.id,4096602337);
assert.deepEqual(aFace.contacts[0].slots,[0,2]);
assert.deepEqual([native[0][4]>>4,native[1][6]>>4,native[0][4]&3,native[1][6]&3],[1,1,0,2]);
assert.deepEqual([native[0][22], native[0][23], native[0][34]&3, native[0][36]&1],[1,1,2,0]);
assert.equal(native[6][39],16+2*(native[0][35]&1)+(native[0][36]&1));
assert.equal(native[1][46],(native[0][35]>>1)+2*(native[0][36]>>1));
assert.deepEqual([electric[0][7],electric[6][7]],[1,2]);
for(const k of [3,4]) assert.equal(electric[0].readInt8(k)+electric[6].readInt8(k),0);

const root=resolve(collider,"docs/LSS");
const bytes=readFileSync(resolve(root,"engine/lss.wasm"));
const reader=resolve(root,"electric-field.js");
const kernel_sha256=digest(bytes), reader_sha256=digest(readFileSync(reader));
assert.equal(kernel_sha256,"2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
assert.equal(reader_sha256,"6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6");
const kernel=(await WebAssembly.instantiate(bytes)).instance.exports;
const {ElectricField,rational}=await import(pathToFileURL(reader));
const q=s=>kernel.electric_charge_thirds(s);
const links=[...edges(A),...edges(B).slice(0,5)];
const incidence=ring=>links.map(([i,j])=>edges(ring).reduce((v,[a,b])=>v+Number(a===i&&b===j)-Number(a===j&&b===i),0));
const da=incidence(A), db=incidence(B);
const dot=(x,y)=>x.reduce((s,a,i)=>s+a*y[i],0);
assert.equal(dot(da,db),-1);

// A path transposition restores every relay. The direct exchange followed
// by the complementary path transposition restores the endpoints too.
function swap(path) {
    const forward=path.slice(1).map((b,i)=>[path[i],b]);
    return forward.concat(forward.slice(0,-1).toReversed());
}
const around=(ring,k=0)=> {
    const r=ring.slice(k).concat(ring.slice(0,k));
    return [[r[0],r[1]], ...swap([...r.slice(1),r[0]])];
};
const access=i=>swap(A.slice(0,i+1));
const via=(load,word)=>[...load,...word,...load.toReversed()];
const cycle=i=>[...swap(A.slice(i+2,i+5)),...swap(A.slice(i,i+3))];
const deliver=[[0,1],[2,3],[4,5]];
// These complete words are fixed across launches. A compares each holder
// with its vacant successor. B compares 0 with colour 6 once. For 2 and 4
// put that holder at 0, compare against vacancy 1 on the same B rim with
// reversed traversal and undo the access. Exactly one holder carries the tag.
const words={
    A:launch.flatMap(i=>around(A,i)),
    B:[...around(B), ...[2,4].flatMap(i=>via(access(i),around(B,5).toReversed()))],
    cycle:cycle(0), receiver_cycle:cycle(1), deliver,
    reference_swap:swap(B.slice(1,5))
};
const initial=[0,6,0,0,0,0,1,2,3,0];
const opening=[0,0,0,0,0,0,0,1,2,3,3];
const sites=owners.map(BigInt);
const endpoints=links.map(([i,j])=>[sites[i],sites[j]]);
const times=(n,x)=>x.map(v=>n*v||0);
let exchanges=0;
function trial(branch,i,tag) {
    const stocks=new Map(sites.map((a,k)=>[a,initial[k]]));
    const field=new ElectricField(endpoints,[],endpoints.map(([a,b],k)=>[a,b,rational(opening[k])]));
    const inventory=()=>sites.map(a=>stocks.get(a));
    function gauss() {
        for (const a of sites) assert.deepEqual(field.enclosed([a]),rational(q(stocks.get(a))));
    }
    function book([s,t],op="exchange",outcome=0) {
        const r=field.compare(kernel,op,stocks,sites[s],sites[t],outcome);
        assert.deepEqual(r.peer,rational(-r.outward.n,r.outward.d));
        assert.equal(r.term.changeThirds,q(r.term.left)-q(r.before[0]));
        if(op==="exchange") {
            assert.deepEqual([r.term.left,r.term.right,r.term.amplitudeHalves],[r.before[1],r.before[0],2]);
            exchanges++;
        }
        gauss();
        return r.term;
    }
    const run=word=>word.forEach(e=>book(e));
    const flux=()=>endpoints.map(([a,b])=>{
        const f=field.read(a,b);
        assert.equal(f.d,1n);
        return Number(f.n);
    });
    const snap=()=>({stocks:inventory(),field:flux()});
    gauss();
    const birth=book([0,1],"repair",branch);
    assert.equal(Math.abs(birth.amplitudeHalves),1);
    if(inventory()[0]!==tag) book([0,1]);
    book([1,9]);
    run(access(i));
    const base=snap();
    assert.equal(base.stocks[i],tag);
    assert.equal(field.enclosed(A.map(j=>sites[j])).n,BigInt(q(tag)));
    assert.equal(base.stocks[9],9-tag);

    function check(word,delta) {
        const before=snap();
        const readings=[];
        for (const sign of [1,-1]) {
            const w=sign===1 ? word : word.toReversed();
            run(w);
            assert.deepEqual(inventory(),before.stocks);
            const diff=flux().map((v,k)=>v-before.field[k]);
            assert.deepEqual(diff,times(sign,delta));
            readings.push(diff);
            run(w.toReversed());
            assert.deepEqual(snap(),before);
        }
        return readings;
    }
    const measures={};
    for (const [name,ring,scale,d] of [["A",A,-q(tag),da],["B",B,1-q(tag),db]]) {
        const delta=times(scale,d);
        const direct=check(via(access(i),around(ring)),delta);
        const fixed=check(words[name],delta);
        assert.deepEqual(direct,fixed);
        run(deliver);
        const received=check(via(deliver.toReversed(),words[name]),delta);
        assert.deepEqual(received,fixed);
        run(deliver.toReversed());
        measures[name]=fixed;
    }
    if (tag===5) {
        // Compare with the parked neutral sibling at 6. The colour moves
        // to 9 and back. The total compensating charge is unchanged.
        run(words.reference_swap);
        assert.equal(inventory()[6],4);
        assert.equal(inventory()[9],1);
        measures.B_neutral_reference=check(words.B,times(3,db));
        assert.equal(dot(measures.A[0],measures.B_neutral_reference[0]),-9);
        run(words.reference_swap.toReversed());
        assert.deepEqual(snap(),base);
    }
    const arrivals=[];
    for(let j=1;j<=3;j++) {
        run(words.cycle);
        arrivals.push(inventory().indexOf(tag));
        assert.equal(arrivals.at(-1),(i+2*j)%6);
    }
    assert.deepEqual(snap(),base);
    run(words.cycle);run(deliver);
    const first=snap();
    run(deliver.toReversed());run(words.cycle.toReversed());
    run(deliver);run(words.receiver_cycle);
    assert.deepEqual(snap(),first);
    run(words.receiver_cycle.toReversed());run(deliver.toReversed());
    assert.deepEqual(snap(),base);
    return {birth,record:{holder:i,base,arrivals,after_cycle_and_delivery:first,changes:measures}};
}
const births=[],checks={};
for(const [name,tag] of [["charged",5],["neutral",4]]) {
    const trials=Array.from({length:4},(_,b)=>launch.map(i=>trial(b,i,tag)));
    for (const group of trials) {
        for(const c of group) assert.deepEqual(c.birth,group[0].birth);
        if(tag===5) births.push(group[0].birth);
        assert.deepEqual(group.map(c=>c.record),trials[0].map(c=>c.record));
    }
    checks[name]=trials[0].map(c=>c.record);
}
const boundary_overlap=dot(checks.charged[0].changes.A[0],checks.charged[0].changes.B[0]);
assert.equal(boundary_overlap,-12);
console.log(JSON.stringify({release:meta.release,run:meta.run,manifest_sha256,files,
    selected_bytes_sha256,kernel_sha256,reader_sha256,
    address_base:geometry.address_base,indices,owners,A:aFace,B:bFace,holders:launch.map(i=>owners[i]),
    archive_lower_receiver:owners[6],links,initial,opening,births,words,checks,exchanges,boundary_overlap},null,2));
