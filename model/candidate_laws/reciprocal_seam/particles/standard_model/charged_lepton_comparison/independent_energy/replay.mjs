// Read both ends of every trial seam and keep the strict repair's electric word.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const {edges, scale, references, colours, pair, trials} = JSON.parse(readFileSync(0, "utf8"));
const directory = resolve(process.argv[2], "docs/LSS");
const binary = readFileSync(resolve(directory, "engine/lss.wasm"));
const reader = resolve(directory, "electric-field.js");
const {ElectricField, rational, showFraction, materialTerms} = await import(pathToFileURL(reader).href);
const kernel = (await WebAssembly.instantiate(binary)).instance.exports;
const sha = data => createHash("sha256").update(data).digest("hex");
const sites = [...new Set(edges.flat())];
const charge = x => kernel.electric_charge_thirds(x);
const [a, b] = pair;
const unit = BigInt(scale);
const half = 3n * unit / 2n;
assert.ok(a < b && edges.some(([x,y]) => x === a && y === b));
assert.deepEqual(Array.from({length: 7}, (_,i) => charge(i)), [0,1,1,1,0,-3,-3]);

// Every post-birth word uses just vacancy and single columns.
for (let i = 0; i <= 5; i++) for (let j = 0; j <= 5; j++) {
    const terms = materialTerms(kernel, "repair", i, j);
    assert.equal(terms.length, 1);
    const t = terms[0];
    assert.deepEqual([t.left, t.right, t.amplitudeHalves, t.changeThirds], [i, j, 2, 0]);
}

function weigh(field, stocks) {
    let squared = 0n;
    const divergence = new Map(sites.map(x => [x, 0n]));
    for (const [x,y] of edges) {
        const f = field.read(x, y);
        assert.deepEqual(field.read(y, x), rational(-f.n, f.d));
        assert.equal(unit % f.d, 0n);
        const amount = f.n * (unit / f.d);
        divergence.set(x, divergence.get(x) + amount);
        divergence.set(y, divergence.get(y) - amount);
        squared += amount * amount;
    }
    for (const [x,v] of divergence)
        assert.equal(v, BigInt(charge(stocks.get(BigInt(x)))) * unit);
    return squared;
}

function readTrial({single, scaled_mean_flux}) {
    const start = edges.map(([x,y],i) => {
        const flux = BigInt(scaled_mean_flux[i]) - (x === a && y === b ? half : 0n);
        return [x, y, rational(flux, unit)];
    });
    const fields = [];
    const columns = [];
    let total = 0n;
    for (let branch = 0; branch < 4; branch++) {
        const field = new ElectricField(edges, [], start);
        const stocks = new Map(sites.map(x => [BigInt(x), 0]));
        for (const group of [colours, references])
            group.forEach((x,i) => stocks.set(BigInt(x), i+1));
        stocks.set(BigInt(single), 5);
        stocks.set(BigInt(a), 6);
        weigh(field, stocks);
        const {term} = field.compare(kernel, "repair", stocks, a, b, branch);
        const sum = weigh(field, stocks);
        assert.deepEqual(field.enclosed([single]), rational(-3));
        assert.deepEqual(field.enclosed([...pair,...colours]), rational(0));
        assert.deepEqual(field.enclosed(references), rational(3));
        columns.push([term.left, term.right, term.amplitudeHalves, term.coin, term.changeThirds]);
        total += sum;
        fields.push({field, stocks, sum});
    }
    assert.deepEqual(columns, [[4,5,1,0,3], [5,4,-1,0,0], [4,5,1,1,3], [5,4,-1,1,0]]);
    const work = showFraction(rational(total, 4n * 18n * unit * unit));
    const branchWork = fields.slice(0,2).map(({sum}) => showFraction(rational(sum,18n*unit*unit)));
    const [first, second] = fields;
    first.field.compare(kernel, "exchange", first.stocks, a, b, 0);
    assert.deepEqual(first.stocks, second.stocks);
    assert.deepEqual(first.field.seams, second.field.seams);
    // The same stock with a retained wrong electric link fails the joint comparison.
    const wrongLink = fields[2].field.read(a, b);
    assert.notDeepEqual(wrongLink, second.field.read(a, b));
    let norm = 0, fullOverlap = 0;
    for (const [left,right,amplitude,coin] of columns) {
        const reversed = columns.find(([l,r,,c]) => l === right && r === left && c === coin);
        norm += amplitude * amplitude;
        fullOverlap += amplitude * reversed[2];
    }
    // No reversed column has the same location record. Copying it removes
    // all interference between the two locations, even with a matched link.
    assert.ok(columns.every(([left,right]) => left !== right));
    const odd = rational(norm - fullOverlap, 2*norm);
    const copied = rational(norm, 2*norm);
    assert.deepEqual(odd, rational(1));
    assert.deepEqual(copied, rational(1,2));
    return {single, branchWork, work, odd_pair_with_link: showFraction(odd),
        odd_pair_if_location_copied: showFraction(copied),
        scaled_mean_sha256: sha(JSON.stringify(scaled_mean_flux))};
}

console.log(JSON.stringify({
    wasm_sha256: sha(binary), electric_reader_sha256: sha(readFileSync(reader)),
    quiet_input_columns: 36, strict_columns_per_trial: 4,
    charge_thirds_single_five_site_reference: [-3,0,3],
    splits: trials.map(readTrial)
}));
