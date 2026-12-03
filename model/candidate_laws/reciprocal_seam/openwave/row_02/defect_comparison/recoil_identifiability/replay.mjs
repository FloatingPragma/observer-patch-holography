import {readFile} from 'node:fs/promises';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const base=pathToFileURL(resolve(process.argv[2],'docs/LSS')+'/');
const sha=bytes=>createHash('sha256').update(bytes).digest('hex');
async function pinned(name,expected){
  const bytes=await readFile(new URL(name,base));
  if(sha(bytes)!==expected)throw Error('Different registered input: '+name);
  return bytes;
}
const [routes,wasm,receipts]=await Promise.all([
  pinned('data/colour-routes.json','27e0be495d0a889398fd740d5c5cf228dbf723b18070ceda8d9701b7f765b0e4'),
  pinned('engine/exchange.wasm','5f8f8c1d1b2c2270445c042c6b9a33fceb6eca9a448b595edb7bdf54fa37db36'),
  pinned('data/momentum-receipts.bin','187325f8bbc5eab0368f96f0e80cf53706d1926e5522375223f48053320b1fcf')
]);
const {momentumMenu,momentumTrial}=await import(new URL('recoil-spectrum.js',base));
const menu=momentumMenu(JSON.parse(routes));
if(menu.length!==1584 || receipts.length!==menu.length*32)throw Error('The registered measurement family has changed');
const api=(await WebAssembly.instantiate(wasm)).instance.exports;
const samples=[];
const fullRegister = process.argv.includes('--all');
const speedTest = process.argv.includes('--speed-test');
const selectedIds = ['exchange','dirac-heavy'].flatMap(instrument =>
  (speedTest ? [2,4,8] : [2,4,6]).map(mode => 'l202-4293383343-momentum-18-'+instrument+'-'+mode));
for(const [index, setting] of menu.entries()){
  const {id, instrument, mode, n:ports, board, fixture} = setting;
  if(!fullRegister && !selectedIds.includes(id))continue;
  const {reading,shots,currentShots}=momentumTrial(setting,api);
  const digest=sha(JSON.stringify(reading));
  if(digest!==receipts.subarray(32*index,32*(index+1)).toString('hex'))throw Error('Different replay: '+id);
  samples.push({id,instrument,mode,ports,board,fixture,shots,digest,translation:reading.translation_hits,
    early:reading.early_clock_hits,late:reading.final_clock_hits,lateExposure:reading.clock_t,
    ...(speedTest ? {currentShots,currentHits:reading.current_hits} : {}),
    priorSingleSettingTestExcluded:reading.positive_relativistic_mass_excluded});
}
if(samples.length!==(fullRegister ? menu.length : selectedIds.length))throw Error('Missing registered settings');
console.log(JSON.stringify(samples));
