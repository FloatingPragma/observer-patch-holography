// Compares the Lean transcription of `term` (ColourBlind.lean) with the Collider's WASM kernel, term by term.
//
// Run from the RER root:
//   (cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/premises/fractional_endpoints/ColourBlind.lean) \
//     | node model/candidate_laws/reciprocal_seam/openwave/premises/fractional_endpoints/kernel_table.mjs COLLIDER
//
// COLLIDER is a checkout of https://github.com/muellerberndt/large-defect-collider (default: the folder
// large-defect-collider beside the RER checkout). The Lean output arrives on standard input; its `#eval` line is the
// transcribed table. Writes kernel-table.json beside this file.
import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = process.env.RER_ROOT || resolve(HERE, '../../../../../..');
const LDC = resolve(process.argv[2] || join(ROOT, '..', 'large-defect-collider'));
const sha = bytes => createHash('sha256').update(bytes).digest('hex');

const wasm = readFileSync(join(LDC, 'docs/LSS/engine/lss.wasm'));
const {materialTerms} = await import(pathToFileURL(join(LDC, 'docs/LSS/electric-field.js')).href);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
let table = '';
for (const [code, op] of [[0, 'repair'], [1, 'exchange'], [2, 'withhold']]) for (let l = 0; l < 7; l++) for (let r = 0; r < 7; r++)
  materialTerms(kernel, op, l, r).forEach((t, br) => {
    table += `${code},${l},${r},${br},${t.left},${t.right},${t.amplitudeHalves},${t.coin === null ? -1 : t.coin},${t.collar === null ? 'n' : t.collar},${t.changeThirds};`;
  });

const leanOutput = readFileSync(0, 'utf8');
const line = leanOutput.split('\n').map(s => s.trim()).find(s => /^"(\d+,-?\d+,.*;)"$/.test(s));
if (!line) throw Error('no term table in the Lean output on standard input');
const lean = line.slice(1, -1);
const result = {
  release: '20261203-electric-seams-v1',
  inputs: {'ColourBlind.lean_sha256': sha(readFileSync(join(HERE, 'ColourBlind.lean'))),
    'docs/LSS/engine/lss.wasm_sha256': sha(wasm),
    'docs/LSS/electric-field.js_sha256': sha(readFileSync(join(LDC, 'docs/LSS/electric-field.js')))},
  wasm_terms: table.split(';').length - 1, lean_terms: lean.split(';').length - 1, identical: lean === table,
};
writeFileSync(join(HERE, 'kernel-table.json'), JSON.stringify(result, null, 1) + '\n');
console.log(JSON.stringify(result));
