// Observe the three openings and the first comparison on the archived patch.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {SphereField} = await import(pathToFileURL(process.argv[2]));
const {left, right, corners, inputs} = JSON.parse(readFileSync(0, 'utf8'));
const chart = {left, right, corners, faces: corners.length};
const load = e => new SphereField(chart).load(e.map(x => ({n: BigInt(x), d: 1n})));
const show = ({n,d}) => n.toString() + '/' + d.toString();
const x = f => show({n: f.E.slice(0,6).reduce((a,b) => a+b)
    - f.E.slice(6,12).reduce((a,b) => a+b), d: f.den});

const rows = inputs.map(e => {
    const f = load(e);
    const pulse = load(e.map((v,i) => (i === 3 || i === 9) ? v : 0));
    const c = left.map((f,i) => i >= 12 ? 0 : f === 0 ? 1 : -1);
    const mode = new SphereField(chart).load(c.map(z => ({
        n: BigInt(z*(e[3]-e[9])), d: 12n
    })));
    const cost = show(pulse.form()), part = show(mode.form());
    const before = x(f);
    f.step();
    pulse.step();
    mode.step();
    assert.equal(show(pulse.form()), cost);
    assert.equal(show(mode.form()), part);
    return [before, x(f), show(f.seam(24)), show(f.seam(12)), cost, part];
});

// Independent confinement control, subtracting the opening with both writes zero.
const quiet = load(left.map((_, i) => i === 3 ? 3 : i === 9 ? -3 : 0));
const q = show(quiet.form());
const steps = 12;
for (let n = 1; n <= steps; n++) {
    quiet.step();
    assert.equal(show(quiet.form()), q);
    assert(quiet.E.slice(12).every(a => a === 0n));
    assert(quiet.b.slice(2).every(a => a === 0n));
}
console.log(JSON.stringify({rows, steps}));
