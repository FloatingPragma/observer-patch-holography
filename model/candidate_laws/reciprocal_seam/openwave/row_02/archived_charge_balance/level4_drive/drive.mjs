// Pulse one registered face and compare the ordinary repair with a booked stock exchange.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {execFileSync} from "node:child_process";
import {readFileSync, writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [option, checkout, mode] = process.argv.slice(2);
assert.ok(option === "--collider" && checkout && ["--verify", "--write"].includes(mode),
          "use --collider PATH --verify or --write");
const root = resolve(checkout, "docs/LSS");
const file = name => new URL(name, import.meta.url);
const normalized = path => readFileSync(path, "utf8").replaceAll("\r\n", "\n");
const sha = value => createHash("sha256").update(value).digest("hex");
const revision = execFileSync("git", ["-C", checkout, "rev-parse", "HEAD"], {encoding:"utf8"}).trim();
assert.equal(revision, "dd5ee41355634869899bac67bb2fef242e67c3cf");
const binary = readFileSync(resolve(root, "engine/lss.wasm"));
const readers = Object.fromEntries(["sphere-field.js", "electric-field.js"].map(name =>
    [name, sha(normalized(resolve(root, name)))]));
assert.deepEqual(readers, {
    "sphere-field.js": "f03c0a550c047cdd0fa3a1f424bd6e8b16a0f52a26886147bb3692eb9a023f6e",
    "electric-field.js": "6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6",
});
assert.equal(sha(binary), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const {sphereChart, SphereField, faceCycle} = await import(pathToFileURL(resolve(root, "sphere-field.js")));
const {materialTerms, rational, showFraction} = await import(pathToFileURL(resolve(root, "electric-field.js")));

const source = 3361, receiver = 3363, partner = 3372;
const release = "20261203-electric-seams-v1";
const sourceText = normalized(file("source.jsonl"));
assert.equal(sha(sourceText), "e24e5adfbcc5351198d181c9ca0bbbf5c3fe7ebbc8b3f3b91059a0b9b8f6eca1");
const archived = sourceText.trim().split("\n").map(line => JSON.parse(line));
assert.deepEqual(archived.map(r => [r.release, r.run, r.record.cut, Number(r.observer)]),
                 [source,receiver,partner].map(a => [release, "level4", 2, a]));
const [donor, target, sibling] = archived;
assert.deepEqual([donor.record.formed_partner_slot,sibling.record.formed_partner_slot],[0,2]);
assert.equal(donor.record.book_receipts[0].status, "strict");
assert.equal(donor.record.book_receipts[0].book_dependency_depth, 17);
assert.deepEqual(archived.map(r => r.record.final_home_load), [1,0,1]);
assert.deepEqual(archived.map(r => r.electric.primary_charge), [-3,0,0]);
assert.deepEqual(donor.electric.idle_exchange_and_return,
                 {slot:1,outward_after_exchange:3,outward_after_return:0});
assert.deepEqual(target.electric.idle_exchange_and_return,
                 {slot:0,outward_after_exchange:-3,outward_after_return:0});
const seed = "2026120113";
const chart = sphereChart({level:4, seed});
assert.equal(chart.owners.length, 5113);
function seam(a, b) {
    const dart = [0,1,2].map(j => 3*a+j).find(j => chart.peers[j] === b);
    assert.ok(dart !== undefined && chart.seamOfDart[dart] >= 0);
    return chart.seamOfDart[dart];
}
const activeFace = chart.right[seam(source, receiver)];
const loop = faceCycle(chart, activeFace);
assert.deepEqual(loop, [3360,3363,3361,3602,3603,3600]);
const initialFlux = [[partner,source,-3],[source,3602,-3],[3602,3603,-2],[3603,3600,-1]];
function addFlux(field, a, b, amount) {
    field.kickSeam(seam(a,b), rational(a < b ? amount : -amount));
}
function compare(field, stocks, operation, a, b, select) {
    const terms = materialTerms(kernel, operation, stocks[a], stocks[b]);
    if (!select) assert.equal(terms.length, 1);
    const x = select ? terms.find(select) : terms[0];
    assert.ok(x);
    addFlux(field, a, b, x.changeThirds);
    stocks[a] = x.left;
    stocks[b] = x.right;
    return x;
}
function gauss(field, stocks) {
    const divergences = field.gauss();
    assert.ok(chart.owners.every((a, i) =>
        showFraction(divergences[i]) === String(kernel.electric_charge_thirds(stocks[a] ?? 0))));
}
function electricWork(before, after) {
    return rational(after.n**2n * before.d**2n - before.n**2n * after.d**2n,
                    36n * before.d**2n * after.d**2n);
}
function run(pulse, operation) {
    const field = new SphereField(chart);
    const stocks = {[source]:0,[receiver]:0,[partner]:6,3602:1,3603:2,3600:3};
    for (const [a,b,q] of initialFlux) addFlux(field, a, b, q);
    gauss(field, stocks);
    const born = compare(field, stocks, "repair", source, partner,
                         x => x.left === 5 && x.right === 4 && x.coin === 0);
    assert.equal(born.changeThirds, -3);
    // Custody is identifiable on this preparation because only one owner holds a lower.
    const lowerOwners = () => Object.keys(stocks).filter(owner => stocks[owner] === 5).map(Number);
    assert.deepEqual(lowerOwners(), [source]);
    gauss(field, stocks);
    field.kickFace(activeFace, rational(pulse));
    field.step();
    gauss(field, stocks);
    const initialWord = {...stocks};
    const initialField = field.digest();
    const before = field.read(source, receiver);
    compare(field, stocks, operation, source, receiver);
    assert.deepEqual(lowerOwners(), [operation === "exchange" ? receiver : source]);
    gauss(field, stocks);
    const after = field.read(source, receiver);
    const peer = field.read(receiver, source);
    assert.deepEqual(peer, rational(-after.n, after.d));
    const outward = electricWork(before, after);
    const atDelivery = [stocks[source],stocks[receiver]];
    const released = field.clone();
    const freeStocks = {...stocks};
    // Keep the receiver coupled by ordinary repair and read a third owner's rim at the next field update.
    released.step();
    compare(released, freeStocks, "repair", source, receiver);
    assert.deepEqual(freeStocks, stocks);
    gauss(released, freeStocks);
    const remote = released.read(3360, receiver);
    compare(field, stocks, operation, source, receiver);
    gauss(field, stocks);
    assert.deepEqual(stocks, initialWord);
    assert.equal(field.digest(), initialField);
    const returned = electricWork(after, field.read(source, receiver));
    assert.deepEqual(returned, rational(-outward.n,outward.d));
    return {pulse, operation, incoming_thirds:showFraction(before),
            delivered_stocks:atDelivery, outgoing_thirds:[showFraction(after),showFraction(peer)],
            link_work_forward_and_inverse:[showFraction(outward),showFraction(returned)],
            third_owner_one_field_step_later_thirds:showFraction(remote)};
}

for (let other = 0; other < 7; other++) {
    for (const stocks of [[5,other],[other,5]]) {
        const terms = materialTerms(kernel, "repair", ...stocks);
        assert.equal(terms.length, 1);
        const {left,right,changeThirds,amplitudeHalves} = terms[0];
        assert.deepEqual([left,right,changeThirds,amplitudeHalves], [...stocks,0,2]);
    }
}
const panels = [-3,0,3].flatMap(pulse =>
    ["repair","withhold","exchange"].map(op => run(pulse,op)));
assert.deepEqual(panels.filter(p => p.operation === "exchange").map(p => p.link_work_forward_and_inverse[0]),
                 ["11/36","5/36","-1/36"]);
const receipt = {
    release, run:"level4", manifest_sha256:"c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6",
    revision, wasm_sha256:sha(binary), reader_sha256:readers, archived_rows_sha256:sha(sourceText),
    seed, chart_owners:chart.owners.length, source, receiver, partner, active_face:activeFace, pulse_rim:loop,
    prepared_nonzero_flux_thirds:initialFlux, panels,
};
if (mode === "--write") writeFileSync(file("drive.json"), JSON.stringify(receipt, null, 2)+"\n");
else assert.deepEqual(receipt, JSON.parse(normalized(file("drive.json"))));
console.log("Verified nine source interventions, full inverse, third-owner reads and oriented lower repair columns.");
