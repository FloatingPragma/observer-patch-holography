// Read the released collider's material-wave exports on a closed, surveyed port ring.
import {readFile} from 'node:fs/promises';
import assert from 'node:assert/strict';

const api = (await WebAssembly.instantiate(await readFile(process.argv[2]))).instance.exports;
const result = {};
for (const size of [18, 24, 30]) {
    const ring = [];
    for (let carrier = 0; carrier < size; carrier++) {
        const drives = [];
        for (const sign of [0, 1, -1]) {
            assert(api.material_reset(size));
            for (let i = 0; i < size; i++) assert(api.material_edge(i, (i+1)%size, 1));
            for (let i = 0; i < size; i++) {
                const phase = 2*Math.PI*carrier*i/size + (i === 0 ? sign*Math.PI/2 : 0);
                assert(api.material_prepare(i, Math.cos(phase)/Math.sqrt(size), Math.sin(phase)/Math.sqrt(size)));
            }
            assert(api.material_seal());
            const epochs = [];
            for (let t = 0; t <= 8; t++) {
                if (t) for (let quarter = 0; quarter < 4; quarter++) assert(api.material_step(.25));
                epochs.push(Array.from({length:size}, (_,i)=>[api.material_component(i,0),api.material_component(i,1)]));
            }
            drives.push(epochs);
        }
        ring.push(drives);
    }
    result[size] = ring;
}
console.log(JSON.stringify(result));
