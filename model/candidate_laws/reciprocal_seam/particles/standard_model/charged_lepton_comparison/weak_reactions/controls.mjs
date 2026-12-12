// Independent LDC reading of every path and the signed contact controls.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {custody} from "./custody.mjs";

const root = resolve(process.argv[2], "docs/LSS");
const read = path => readFileSync(resolve(root, path));
const sha = bytes => createHash("sha256").update(bytes).digest("hex");
const {decodeCamera} = await import(pathToFileURL(resolve(root, "player-camera.js")));
const {materialTerms} = await import(pathToFileURL(resolve(root, "electric-field.js")));
const bytes = read("data/player-electric/row9.json");
const wasm = read("engine/lss.wasm");
assert.equal(sha(bytes), "c0860409023144b2658b6594d4cee3328e08152ef3b2e1e2a25bf0213066e9be");
assert.equal(sha(wasm), "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916");
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const camera = decodeCamera(JSON.parse(bytes));
const charge = code => kernel.electric_charge_thirds(code);
const terms = (a,b) => materialTerms(kernel, "repair", a, b);
const stocks = [0, 1, 2, 3, 4, 5, 6];
const columns = stocks.flatMap(x => stocks.map(y => terms(x, y)));
for (const a of stocks) for (const b of stocks) {
    const [swap] = materialTerms(kernel, "exchange", a, b);
    assert.deepEqual([swap.left, swap.right, swap.amplitudeHalves, swap.changeThirds],
        [b, a, 2, charge(b)-charge(a)]);
}
const births = new Map();
for (const edge of camera.gateways.filter(edge => edge.strict)) {
    for (const [i, x, peer] of [[0, edge.a, edge.b], [1, edge.b, edge.a]]) {
        births.set(x, {peer, rank:edge.rank, code:edge.receipts[i] === 18 ? 6 : 0});
    }
}

// Begin at the intervening contact, before looking at either electric output.
const chains = [];
for (const middle of camera.gateways.filter(edge => edge.rank && !edge.strict)) {
    for (const [b,c] of [[middle.a, middle.b], [middle.b, middle.a]]) {
        const earlier = births.get(b), later = births.get(c);
        if (!earlier || !later || earlier.code === later.code ||
            !(earlier.rank < middle.rank && middle.rank < later.rank)) continue;
        chains.push([earlier.peer, b, c, later.peer]);
    }
}

// Fresh four-site copies on each of the two possible orientations of the path.
// The original first pair, a withheld first service and five different blockers
// confront the same middle and last service, with other contacts switched off.
const comparisons = [];
for (const [a,b] of [[0,6],[6,0]]) {
    const first = terms(a,b);
    const second = terms(a,b);
    assert.equal(first.length, 4);
    let signedWords = 0;
    for (const f of first) {
        const [middle] = terms(f.right, a);
        assert.deepEqual([middle.left, middle.right, middle.changeThirds], [f.right, a, 0]);
        for (const s of terms(middle.right,b)) {
            assert.notEqual(s.collar, null);
            signedWords++;
        }
    }
    for (const f of materialTerms(kernel, "withhold", a, b)) {
        for (const m of terms(f.right, a)) {
            assert.notEqual(m.collar, null);
            assert.deepEqual(terms(m.right, b).map(t => t.collar), [null]);
        }
    }
    const blockers = [];
    for (const code of [1,2,3,4,5]) {
        const [pass] = terms(code, a);
        assert.deepEqual([pass.left,pass.right,pass.collar,pass.changeThirds], [code,a,null,0]);
        assert.deepEqual(terms(pass.right,b),second);
        blockers.push(code);
    }
    // On the last gateway fix the three colour stations on the right side.
    // A controlled whole exchange interchanges the two full electric words.
    const cuts = {};
    let odd = 0, copied = 0;
    for (const s of second) {
        const labels = [charge(s.left), charge(s.right) + 3];
        assert.equal(labels[0]+labels[1], 0);
        const label = labels.join(",");
        cuts[label] = (cuts[label] ?? 0) + s.amplitudeHalves ** 2 / 4;
        const [out] = materialTerms(kernel,"exchange",s.left,s.right);
        assert.equal(out.amplitudeHalves, 2);
        const opposite = second.find(t => t.coin === s.coin && t.collar === s.collar &&
            t.left === out.left && t.right === out.right &&
            t.changeThirds === s.changeThirds + out.changeThirds);
        assert.equal(opposite.amplitudeHalves, -s.amplitudeHalves);
        odd += (s.amplitudeHalves-opposite.amplitudeHalves) ** 2 / 16;
        // Keeping a sharp charge flag leaves orthogonal pointer records on opposite branches.
        assert.notEqual(charge(s.left), charge(opposite.left));
        copied += (s.amplitudeHalves**2 + opposite.amplitudeHalves**2) / 16;
    }
    assert.equal(odd, 1);
    assert.equal(copied, 0.5);
    assert.deepEqual(cuts, {"0,0":0.5,"-3,3":0.5});
    comparisons.push({path:[a,b,a,b], signedWords, blockers, cuts,
        oddAfterBirth:odd, oddAfterSharpWhichEndCopy:copied});
}
console.log(JSON.stringify({camera:sha(bytes), wasm:sha(wasm), reader:sha(read("electric-field.js")),
    columns, chains, comparisons, custody:custody(kernel,materialTerms,camera)}));
