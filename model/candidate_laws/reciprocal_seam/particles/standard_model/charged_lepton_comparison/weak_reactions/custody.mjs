import assert from "node:assert/strict";

// Sharp words keep the common collar coin, every stock and every facing flux.
// Along this enrolled line, flux toward the right is the sum of charges to the left.
export function custody(kernel, materialTerms, camera) {
    const line = [1569393504, 1569393600, 1569393424, 1569393427, 1569393426,
        1569393438, 1569393439, 1569393437, 1569393434, 1569393435,
        1569393432, 1569393060, 1569393063, 1569393062, 1569393068];
    const cells = new Map(camera.cells.map(cell => [cell.offset, cell]));
    for (let i=0; i<line.length-1; i++) {
        const peer = cells.get(line[i]).neighbors.find(p => p.offset === line[i+1]);
        assert.ok(peer.verified && peer.enrolled);
    }
    const ref = 3, original = 4, first = 8, last = 10;
    const subjects = [original,first,first+1,last,last+1];
    const stockCharge = Array.from({length:7}, (_,i) => kernel.electric_charge_thirds(i));
    const columns = Array.from({length:49}, (_,k) =>
        materialTerms(kernel,"exchange",Math.floor(k/7),k%7)[0]);
    const permutations = [[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];

    function field(stocks) {
        let sum = 0;
        const flux = stocks.map(x => sum += stockCharge[x]);
        assert.equal(flux.pop(), 0);
        return flux;
    }
    function acting(word, k, term) {
        word.stocks[k] = term.left;
        word.stocks[k+1] = term.right;
        word.flux[k] += term.changeThirds;
    }
    function transpose(word, a, b) {
        assert.ok(a < b);
        const adjacent = k => {
            const entry = columns[7*word.stocks[k]+word.stocks[k+1]];
            assert.equal(entry.amplitudeHalves,2);
            acting(word,k,entry);
        };
        for (let k=a; k<b; k++) adjacent(k);
        for (let k=b-2; k>=a; k--) adjacent(k);
    }
    function copy(word) {
        return {stocks:word.stocks.slice(), flux:word.flux.slice(), coin:word.coin, sign:word.sign};
    }
    function key(word) {
        return [word.coin,word.stocks.join(""),word.flux.join(",")].join("|");
    }

    // Each comparison is on a fresh coherent copy. The tagged pair comes first,
    // followed by the two observed strict slots with the quiet competitor in between.
    function prepare(stocks) {
        let words = [{stocks, flux:field(stocks), sign:1, coin:""}];
        for (const k of [ref,first,first+1,last]) {
            words = words.flatMap(input => {
                const terms = materialTerms(kernel,"repair",input.stocks[k],input.stocks[k+1]);
                assert.equal(terms.length,k === first+1 ? 1 : 4);
                return terms.map(term => {
                    const word = copy(input);
                    acting(word,k,term);
                    if (term.coin !== null) {
                        assert.equal(term.collar,-2);
                        word.coin += String(term.coin);
                        word.sign *= term.amplitudeHalves;
                    } else {
                        assert.equal(term.amplitudeHalves,2);
                    }
                    assert.deepEqual(word.flux,field(word.stocks));
                    return word;
                });
            });
        }
        return words;
    }

    // The interference arm performs a transposition and restores every intermediate.
    // The colour orders return unchanged, so their alternating signs cancel in the overlap.
    const sums = {ordinary:[0,0,0,0,0], rerouted:[0,0,0,0,0], copied:[0,0,0,0,0]};
    let total = 0;
    for (const outer of permutations) for (const left of permutations) for (const right of permutations) {
        const words = prepare([...outer,0,6,...left,0,6,0,6,...right]);
        total += words.length;
        for (const arm of ["ordinary","rerouted"]) {
            if (arm === "rerouted") {
                for (const word of words) transpose(word,original,last+1);
            }
            const amplitude = new Map(words.map(word => [key(word),word.sign]));
            assert.equal(amplitude.size,64);
            for (const w of words) {
                for (const [slot,site] of subjects.entries()) {
                    const other = copy(w);
                    transpose(other,ref,site);
                    const overlap = w.sign * (amplitude.get(key(other)) ?? 0);
                    sums[arm][slot] += overlap;
                    if (arm === "ordinary" && w.stocks[ref] === other.stocks[ref]) {
                        sums.copied[slot] += overlap;
                    }
                }
            }
        }
    }
    const odd = arm => sums[arm].map(value => (1-value/total)/2);
    assert.deepEqual(odd("ordinary"),[1,0.25,0.25,0.25,0.25]);
    assert.deepEqual(odd("rerouted"),[0.25,0.25,0.25,0.25,1]);
    assert.deepEqual(odd("copied"),[0.5,0.25,0.25,0.25,0.25]);
    return {line,reference:line[ref],subjects:subjects.map(i => line[i]),wordCount:total,
        ordinary:odd("ordinary"),bookedTagTransfer:odd("rerouted"),copyReferenceCharge:odd("copied")};
}
