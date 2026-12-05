// Replay a coherent matter instrument on both deposited stationary sources.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const mode = process.argv[2];
assert.ok(['--verify', '--write'].includes(mode), 'Use --verify or --write, optionally followed by the Collider checkout.');
const collider = resolve(process.argv[3] ?? '../large-defect-collider');
const read = file => readFile(resolve(collider, file));
const bytes = await read('docs/LSS/engine/lss.wasm');
const sha = data => createHash('sha256').update(data).digest('hex');
assert.equal(sha(bytes), JSON.parse(await read('docs/LSS/engine/module.json')).sha256);
const {instance: {exports: engine}} = await WebAssembly.instantiate(bytes);
const reader = await read('docs/LSS/electric-field.js');
const {ElectricField, materialTerms, rational, showFraction} = await import(
  pathToFileURL(resolve(collider, 'docs/LSS/electric-field.js')));
const depositURL = new URL('receipt.json', import.meta.url);
const deposited = await readFile(depositURL);
const deposit = JSON.parse(deposited);
const edge = (a,b) => a < b ? [a,b] : [b,a];
const key = (a,b) => edge(a,b).join('_');
const oriented = face => face.map((x,i)=>[x,face[(i+1)%face.length]]);
const plus = (a,b) => rational(a.n*b.d + b.n*a.d, a.d*b.d);
const minus = (a,b) => plus(a,rational(-b.n,b.d));
const zero = rational(0);

function run(panel, throughSupport) {
  const shift = new Map(panel.supported_seams.map(([a,b,c])=>[
    key(a,b), rational(...c.split('/').map(BigInt))]));
  const faces = [...new Map([...panel.incident_faces, panel.launch_face, panel.reflector_face].map(face=>[
    [...face].sort((a,b)=>a-b).join('_'), face])).values()];
  const edges = [...new Map([...panel.supported_seams.map(([a,b])=>[a,b]), ...faces.flatMap(oriented)].map(([a,b])=>[
    key(a,b),edge(a,b)])).values()].sort(([a,b],[c,d])=>a-c || b-d);
  const [a,b] = throughSupport ? edges.find(e=>shift.has(key(...e))) : edge(...panel.launch_head);
  assert.equal(shift.has(key(a,b)), throughSupport);
  const nodes = [...new Set(edges.flat())].sort((x,y)=>x-y);
  const graph = new Map(nodes.map(x=>[x,[]]));
  for (const [x,y] of edges) { graph.get(x).push(y); graph.get(y).push(x); }
  const parent = new Map([[a,a]]), queue=[a];
  for (let i=0; i<queue.length; i++) for (const y of graph.get(queue[i])) if (!parent.has(y)) {
    parent.set(y,queue[i]); queue.push(y);
  }
  const donors = queue.filter(x=>x!==a && x!==b).slice(0,3);
  assert.equal(donors.length,3);
  const matter = new Map(nodes.map(x=>[BigInt(x),4]));
  matter.set(BigInt(a),6); matter.set(BigInt(b),0);
  const blank = new ElectricField(edges,faces);
  for (const u of donors) {
    matter.set(BigInt(u),1);
    for (let x=u; x!==a; x=parent.get(x)) {
      const y=parent.get(x);
      blank.write(x,y,plus(blank.read(x,y),rational(1)));
    }
  }
  const start = n => {
    const field = new ElectricField(edges,faces,edges.map(([x,y])=>[
      x,y,plus(blank.read(x,y), rational(BigInt(n)*(shift.get(key(x,y))?.n??0n),shift.get(key(x,y))?.d??1n))]));
    return {field,matter:new Map(matter), amplitude:1n,private:[]};
  };
  const checkGauss = ({field,matter}) => {
    for (const x of nodes) assert.equal(showFraction(field.enclosed([x])),String(engine.electric_charge_thirds(matter.get(BigInt(x)))));
  };
  const energy = s => [...s.field.seams.values()].reduce((e,f)=>plus(e,rational(f.n*f.n,2n*f.d*f.d)),zero);
  const arms = [-1,0,1].map(n=>[start(n)]);
  for (const [input] of arms) checkGauss(input);
  const switched = plus(energy(arms[0][0]),energy(arms[2][0]));
  const stored = minus(rational(switched.n,2n*switched.d),energy(arms[1][0]));
  assert.equal(showFraction(stored),panel.field_energy_at_unit_switch);
  const matrix = paths => {
    const values=new Map();
    const labels=paths.map(s=>[
      JSON.stringify([...s.matter.values(),...edges.filter(e=>!shift.has(key(...e))).map(e=>showFraction(s.field.read(...e))),
        ...[...s.field.faces.values()].map(f=>showFraction(f.magnetic))]),
      JSON.stringify([...edges.filter(e=>shift.has(key(...e))).map(e=>showFraction(s.field.read(...e))),s.private]),s.amplitude]);
    for (const [v1,h1,c1] of labels) for (const [v2,h2,c2] of labels) if(h1===h2) {
      const position=JSON.stringify([v1,v2]);
      values.set(position,(values.get(position)??0n)+c1*c2);
    }
    const entries=[...values].filter(([,c])=>c!==0n);
    return {entries:entries.sort(), coherent:entries.filter(([p])=>{const [x,y]=JSON.parse(p);return x!==y;}).length};
  };
  const gate=(paths,op,x,y) => paths.flatMap(s=>materialTerms(engine,op,s.matter.get(BigInt(x)),s.matter.get(BigInt(y))).map((t,i)=> {
    const field=new ElectricField(edges,faces);
    field.seams=new Map(s.field.seams);
    for(const [name,face] of s.field.faces) field.faces.get(name).magnetic=face.magnetic;
    const stock=new Map(s.matter);
    const ret=field.compare(engine,op,stock,x,y,i);
    assert.deepEqual(ret.term,t);
    return {field,matter:stock,amplitude:s.amplitude*BigInt(t.amplitudeHalves),
      private:t.coin===null?s.private:[...s.private,[t.coin,t.collar]]};
  }));
  let phases = 0;
  const compare = () => {
    const [negative,base,positive]=arms.map(matrix);
    assert.deepEqual(positive,base); assert.deepEqual(negative,base);
    phases+=base.coherent;
    for(let j=0;j<base.entries.length;j++) assert.notEqual(base.entries[j][1],0n);
  };
  const cal = matrix(gate(arms[1],'withhold',a,b));
  const swap = graph.get(b).find(x=>x!==a);
  assert.notEqual(swap,undefined);
  arms.forEach((paths,n)=>arms[n]=gate(paths,'repair',a,b));
  assert.deepEqual(arms.map(paths=>paths.length),[4,4,4]);
  assert.notDeepEqual(matrix(arms[1]),cal,'The detector must resolve park versus the birth.');
  const original = matrix(arms[1]);
  const phaseReversed = matrix(arms[1].map(s=>({...s,
    amplitude:s.matter.get(BigInt(b))===5?-s.amplitude:s.amplitude})));
  const diagonal = m => m.entries.filter(([p])=>{const [x,y]=JSON.parse(p);return x===y;});
  assert.deepEqual(diagonal(phaseReversed),diagonal(original));
  const phaseControlDistinguished = original.coherent>0;
  if(phaseControlDistinguished) assert.notDeepEqual(phaseReversed,original);
  else assert.deepEqual(phaseReversed,original);
  compare();
  for (let n=0; n<arms.length; n++) arms[n]=gate(arms[n],'exchange',b,swap);
  compare();
  for (let i=0; i<5; i++) {
    for(const paths of arms) for(const path of paths) {path.field.step(rational(1,3)); checkGauss(path);}
    compare();
  }
  if(!throughSupport) assert.ok(phases>0,'The test must compare off-diagonal, not just sharp, data.');
  return {birth:[a,b], exchange:[b,swap], donors, states:arms[1].length, retained_matrix_evaluations:21,
    matched_matrix_comparisons:14,
    summed_nonzero_off_diagonal_entries:phases, seam_count:edges.length, registered_faces:faces.length,
    signed_switch_energy:showFraction(stored), park_control_distinguished:true,
    phase_only_control_distinguished:phaseControlDistinguished};
}

const current={release:deposit.release, manifests:deposit.manifests, source_receipt_sha256:sha(deposited),
  collider_wasm_sha256:sha(bytes), collider_reader_sha256:sha(reader)};
for(const k of ['whole_small_sphere','level202']) current[k]={
  on_exterior_seam:run(deposit[k],false),on_source_seam:run(deposit[k],true)};
const result=new URL('coherent.json',import.meta.url);
if(mode==='--write') {
  const {writeFile}=await import('node:fs/promises');
  await writeFile(result,JSON.stringify(current,null,2)+'\n');
} else assert.deepEqual(current,JSON.parse(await readFile(result)));
console.log(JSON.stringify({level2:current.whole_small_sphere,level202:current.level202}));
