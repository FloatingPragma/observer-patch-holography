import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base = resolve(process.argv[2]);
const {chart,sites,engine} = JSON.parse(readFileSync(0,'utf8'));
const names = ['sphere-field.js','electric-field.js','native-settlement.js',
  'native-preparation.js','whole-sphere.js','sphere-frame.js','causal-set.js',
  'sphere-geometry.js','engine/lss.wasm'];
const hash = createHash('sha256');
for(const name of names) hash.update(name).update('\0').update(readFileSync(resolve(base,name)));
assert.equal(hash.digest('hex'),engine);
const {SphereField}=await import(pathToFileURL(resolve(base,names[0])));
const {ElectricField,materialTerms,rational:r,showFraction:show}=await import(pathToFileURL(resolve(base,names[1])));
const kernel=(await WebAssembly.instantiate(readFileSync(resolve(base,names.at(-1))))).instance.exports;
export {chart, sites, SphereField, ElectricField, materialTerms, r, show, kernel};
