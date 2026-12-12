// Compile all sharp contact records with the Collider's electric kernel.
// The second rule correlates two disjoint swaps and leaves single-tag motion unchanged.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const source = pathToFileURL(resolve(process.argv[2], 'docs/LSS') + '/');
function bound(file, digest) {
    const bytes = readFileSync(new URL(file, source));
    assert.equal(createHash('sha256').update(bytes).digest('hex'), digest);
    return bytes;
}
bound('electric-field.js', '6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const {ElectricField, rational} = await import(new URL('electric-field.js', source));
const code = bound('engine/lss.wasm', '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const kernel = (await WebAssembly.instantiate(code)).instance.exports;
const {ring, compensation, flux, edges} = JSON.parse(readFileSync(0, 'utf8'));
const field = new ElectricField(edges, [], flux.map(([i,j,f])=>[i,j,rational(f)]));
const n = ring.length;
assert.equal(n, 10);
for (const [i,q] of [...ring.map(a=>[a,1]), ...compensation])
    assert.deepEqual(field.enclosed([i]), rational(q));
let calls = 0;
const blanks = new Map(ring.map(owner=>[BigInt(owner), 3]));
function contact(start, operation, i) {
    const a = ring[i], b = ring[(i+1)%n];
    const {before, term, prior, outward, peer} = field.compare(kernel, operation, start, a, b, 0);
    calls++;
    assert.equal(term.amplitudeHalves, 2);
    assert.equal(term.changeThirds, 0);
    assert.deepEqual([term.left, term.right], operation==='exchange' ? before.reverse() : before);
    assert.deepEqual(prior, outward);
    assert.equal(peer.n, -outward.n);
    assert.equal(peer.d, outward.d);
}
function outputs(tags) {
    // One row per actual launch word and per selected single bond.
    const table = [];
    for (let i=0; i<n; i++) for (let j=0; j<(tags.length===1 ? 1 : n); j++) {
        if (tags.length===2 && i===j) continue;
        const input = new Map(blanks);
        input.set(BigInt(ring[i]), tags[0]);
        if (tags.length===2) input.set(BigInt(ring[j]), tags[1]);
        function read(stocks) {
            return tags.map(tag => ring.findIndex(a=>stocks.get(BigInt(a))===tag));
        }
        for (let k=0; k<n; k++) {
            const idle = new Map(input), moving = new Map(input);
            contact(idle, 'withhold', k);
            contact(moving, 'exchange', k);
            const single = read(moving);
            contact(moving, 'exchange', (k+2)%n);
            table.push([read(input),k,read(idle),single,read(moving)]);
        }
    }
    return table;
}
const red = outputs([1]), green = outputs([2]), both = outputs([1,2]);
console.log(JSON.stringify({red, green, both, calls}));
