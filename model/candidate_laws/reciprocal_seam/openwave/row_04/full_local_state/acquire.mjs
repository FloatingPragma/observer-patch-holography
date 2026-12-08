// Bounded execution of the Collider's material columns and complete flux instrument.
// This is an implementation audit on known preparations, not a prospective acquisition.
import assert from 'node:assert/strict';
import {readFileSync,writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {resolve,dirname,relative} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';

const here=dirname(fileURLToPath(import.meta.url));
const args=process.argv.slice(2),flag=args.indexOf('--ldc');
if(flag<0||!args[flag+1]||args.some((x,i)=>i!==flag+1&&!['--ldc','--write'].includes(x)))
  throw Error('Usage: node acquire.mjs --ldc /path/to/large-defect-collider [--write]');
const root=resolve(args[flag+1]);
const files=new Set(['docs/LSS/engine/lss.wasm','src/electric.rs']);
function bindModule(path){
  if(files.has(path))return;
  files.add(path);
  const contents=readFileSync(resolve(root,path),'utf8');
  for(const match of contents.matchAll(/\bfrom\s*['"](\.[^'"]+\.js)['"]/g)){
    const dependency=relative(root,resolve(root,dirname(path),match[1]));
    assert(!dependency.startsWith('..'),'Source dependency escapes the Collider checkout');
    bindModule(dependency);
  }
}
bindModule('docs/LSS/electric-field.js');
bindModule('docs/LSS/work-bay-runtime.js');
const source=Object.fromEntries([...files].sort().map(path=>[path,createHash('sha256').update(readFileSync(resolve(root,path))).digest('hex')]));
const {materialTerms}=await import(pathToFileURL(resolve(root,'docs/LSS/electric-field.js')));
const {UnifiedInstrument}=await import(pathToFileURL(resolve(root,'docs/LSS/work-bay-runtime.js')));
const kernel=(await WebAssembly.instantiate(readFileSync(resolve(root,'docs/LSS/engine/lss.wasm')))).instance.exports;
const columns=[];
for(const operation of ['repair','exchange','withhold'])for(let left=0;left<7;left++)for(let right=0;right<7;right++)
  columns.push({operation,input:[left,right],terms:materialTerms(kernel,operation,left,right)});

// The compiled source code has two flux alternatives. The source-dependent encoding
// identifies which endpoint is charged in each branch; no branch label is omitted.
const instruments=[];
for(const orientation of ['double_to_vacancy','vacancy_to_double']){
  const instrument=new UnifiedInstrument({kernel,orientation,backend:'wasm'});
  const branches=instrument.read(instrument.strict(),'flux');
  const reads=branches.map(branch=>({herald:branch.outcome,weight:branch.probability,
    density:Array.from(branch.state.density),journal:branch.state.journal,
    repeated:instrument.read(branch.state,'flux').map(x=>({outcome:x.outcome,weight:x.probability,journal:x.state.journal})),
    exchanged:instrument.read(instrument.swap(branch.state),'flux').map(x=>({outcome:x.outcome,weight:x.probability,journal:x.state.journal}))}));
  assert.equal(branches.reduce((s,x)=>s+x.probability,0),1);
  instruments.push({orientation,version:instrument.version,labels:instrument.bay.labels,
    certificate:instrument.certificate,backend:instrument.backend,branches:reads});
}
const result={schema:'oph.row4.full-local-state.v1',evidence_kind:'retrospective exact-source and instrument audit',
  source_sha256:source,execution:{material_column_queries:columns.length,
    strict_orientations:2,retained_herald_outcomes_per_orientation:3,
    note:'Column queries and selective probability laws, not sampled histories or elapsed time.'},
  columns,instruments};
const text=JSON.stringify(result,null,2)+'\n',target=resolve(here,'instrument.json');
if(args.includes('--write')){writeFileSync(target,text);console.log('Wrote the bounded Collider column and instrument receipt.');}
else{assert.equal(readFileSync(target,'utf8'),text,'Collider receipt differs');console.log('Verified 147 material columns and both complete flux-herald instruments.');}
