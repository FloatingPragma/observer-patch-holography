// Read the same completed contacts independently from the compiled Collider kernel.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
const url = new URL('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm', import.meta.url);
const buffer = readFileSync(process.argv[2] ?? url);
const digest = createHash('sha256').update(buffer).digest('hex');
if (digest !== '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916') throw Error('kernel digest');
const K = (await WebAssembly.instantiate(buffer)).instance.exports;
if (K.electric_abi_version() !== 1) throw Error('ABI mismatch');
const columns = {};
for (let op = 0; op < 2; op++) {
    for (let x = 0; x < 7; x++) for (let y = 0; y < 7; y++) {
        columns[`${op}${x}${y}`] = Array.from({length: K.electric_term_count(op,x,y)},
            (_, t) => Array.from({length: 6}, (_, k) => K.electric_term_value(op,x,y,t,k)));
    }
}
console.log(JSON.stringify(columns));
