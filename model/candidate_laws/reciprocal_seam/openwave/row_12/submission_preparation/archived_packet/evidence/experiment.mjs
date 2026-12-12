// Complete finite reference calculation. Native translations and a separately commissioned
// coherent controller are kept distinct; the certified weak-pair pointer is never called colour.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync,mkdirSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {resolve,dirname} from 'node:path';
import {fileURLToPath} from 'node:url';
import {gzipSync} from 'node:zlib';
import {ElectricField,rational,showFraction,materialTerms} from '../../docs/LSS/electric-field.js';
import {sectorWrite} from '../../docs/LSS/work-bay.js';
import {UnifiedInstrument} from '../../docs/LSS/work-bay-runtime.js';

const HERE=dirname(fileURLToPath(import.meta.url)),ROOT=resolve(HERE,'../..');
const args=process.argv.slice(2),output=args[0];
if(!output)throw Error('Usage: node science/row12_character/experiment.mjs OUTPUT_DIRECTORY');
const sha=x=>createHash('sha256').update(x).digest('hex');
const sourcePaths=['src/electric.rs','docs/LSS/electric-field.js','docs/LSS/work-bay.js',
  'docs/LSS/work-bay-runtime.js','docs/LSS/engine/lss.wasm',
  'science/row12_character/PROTOCOL.md','science/row12_character/experiment.mjs'];
const hashes=Object.fromEntries(sourcePaths.map(p=>[p,sha(readFileSync(resolve(ROOT,p)))]));
const wasm=readFileSync(resolve(ROOT,'docs/LSS/engine/lss.wasm'));
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
assert.equal(kernel.coherent_abi_version(),1);
const instrument=new UnifiedInstrument({kernel,backend:'wasm'});
const jsInstrument=new UnifiedInstrument({kernel,backend:'js'});
const charges=Array.from({length:7},(_,i)=>kernel.electric_charge_thirds(i));
const loads=[0,1,1,1,1,1,2];
// Frozen native cell incidence, independently checked against the OPH carrier by verify.py.
const edges=[[0,1],[0,5],[0,7],[0,10],[0,11],[1,5],[1,7],[1,8],[1,9],[2,3],
  [2,4],[2,6],[2,10],[2,11],[3,4],[3,6],[3,8],[3,9],[4,5],[4,9],[4,11],
  [5,9],[5,11],[6,7],[6,8],[6,10],[7,8],[7,10],[8,9],[10,11]];
const loop=[[0,1],[1,7],[7,0]],close=(x,y,t=4e-11)=>assert.ok(Math.abs(x-y)<t,`${x} != ${y}`);
const matrixClose=(a,b,t=4e-11)=>{assert.equal(a.length,b.length);for(let i=0;i<a.length;i++)close(a[i],b[i],t);};
const sum=x=>x.reduce((a,b)=>a+b,0),records=[],raw=[];

function preparation(stock,coupling='native'){
  const q=charges.slice();if(coupling==='whole-colour')q[1]=q[2]=q[3]=3;
  const stocks=Array(12).fill(4);stocks[0]=stock;
  if(q[stock]===1){stocks[2]=1;stocks[3]=1;stocks[4]=5;}
  else if(q[stock]===-3){stocks[2]=1;stocks[3]=1;stocks[4]=1;}
  else if(q[stock]===3)stocks[2]=5;
  assert.equal(sum(stocks.map(s=>q[s])),0,'The prepared source has an explicit neutral partner set.');
  const adjacency=Array.from({length:12},()=>[]);for(const [a,b]of edges){adjacency[a].push(b);adjacency[b].push(a);}
  const parent=Array(12).fill(-1),order=[0];parent[0]=0;
  for(const v of order)for(const w of adjacency[v])if(parent[w]<0){parent[w]=v;order.push(w);}
  assert.equal(order.length,12);
  const field=new ElectricField(edges,[[0,1,7]]),subtree=stocks.map(s=>q[s]);
  for(const v of order.slice(1).reverse()){
    field.write(v,parent[v],rational(subtree[v]));subtree[parent[v]]+=subtree[v];
  }
  for(let v=0;v<12;v++)assert.equal(Number(showFraction(field.enclosed([v]))),q[stocks[v]]);
  const base=edges.map(([a,b])=>Number(showFraction(field.read(a,b))));
  let coarsening=null;
  if(q[stock]===1){
    const partner=[2,3,4],owner=v=>partner.includes(v)?'partner':String(v),quotientCharge={};
    for(let v=0;v<12;v++)quotientCharge[owner(v)]=(quotientCharge[owner(v)]??0)+q[stocks[v]];
    assert.equal(quotientCharge['0'],1);assert.equal(quotientCharge.partner,-1);
    assert.ok(Object.entries(quotientCharge).every(([v,c])=>v==='0'||v==='partner'||c===0));
    const internal=edges.filter(([a,b])=>partner.includes(a)&&partner.includes(b));
    assert.deepEqual(internal,[[2,3],[2,4],[3,4]]);
    const cycle=edges.map(([a,b])=>loop.some(([u,v])=>u===a&&v===b)?1:loop.some(([u,v])=>u===b&&v===a)?-1:0);
    const paths=[];
    for(const circulation of [0,1,2]){
      const adjacency=new Map(),balance=Object.fromEntries(Object.keys(quotientCharge).map(k=>[k,0]));
      edges.forEach(([a,b],i)=>{
        const u=owner(a),v=owner(b),f=base[i]+circulation*cycle[i];
        balance[u]+=f;balance[v]-=f;
        if(u!==v&&((f%3)+3)%3!==0){
          if(!adjacency.has(u))adjacency.set(u,[]);if(!adjacency.has(v))adjacency.set(v,[]);
          adjacency.get(u).push(v);adjacency.get(v).push(u);
        }
      });
      assert.deepEqual(balance,quotientCharge);
      const pending=[['0']],visited=new Set(['0']);let found;
      for(const path of pending){
        if(path.at(-1)==='partner'){found=path;break;}
        for(const peer of adjacency.get(path.at(-1))??[])if(!visited.has(peer)){
          visited.add(peer);pending.push([...path,peer]);
        }
      }
      assert.ok(found);
      paths.push({circulationMod3:circulation,fractionalSupportPath:found});
    }
    coarsening={partnerPorts:partner,partnerInternalEdges:internal,quotientChargeThirds:quotientCharge,
      exactlyTwoFractionalPatches:true,allIntegralReferenceCirculationsCoveredModulo3:paths,
      theoremDomain:'StringEndpoint on the quotient owner graph; individual compensator ports are not asserted neutral'};
  }
  return{stocks,q,base,coarsening};
}
function circuit(stock,{direction=1,inverse=false,withheld=false,coupling='native'}={}){
  const prep=preparation(stock,coupling),field=new ElectricField(edges,[[0,1,7]],
    edges.map(([a,b],i)=>[a,b,rational(prep.base[i])])),stocks=new Map(prep.stocks.map((s,i)=>[BigInt(i),s]));
  const route=direction===1?loop:loop.slice().reverse().map(([a,b])=>[b,a]);
  const operations=withheld?[]:inverse?[...route,...route.slice().reverse().map(([a,b])=>[b,a])]:route;
  const terms=[];
  for(const[a,b]of operations){
    const before=[stocks.get(BigInt(a)),stocks.get(BigInt(b))];
    const native=materialTerms(kernel,'exchange',...before);assert.equal(native.length,1);
    const t=native[0];assert.equal(t.amplitudeHalves,2);
    if(coupling==='native')field.compare(kernel,'exchange',stocks,a,b,0);
    else{
      const f=Number(showFraction(field.read(a,b))),d=prep.q[t.left]-prep.q[before[0]];
      field.write(a,b,rational(f+d));stocks.set(BigInt(a),t.left);stocks.set(BigInt(b),t.right);
    }
    terms.push({a,b,before,native:t,appliedChange:coupling==='native'?t.changeThirds:prep.q[t.left]-prep.q[before[0]]});
    for(let v=0;v<12;v++)assert.equal(Number(showFraction(field.enclosed([v]))),prep.q[stocks.get(BigInt(v))]);
  }
  assert.deepEqual(Array.from(stocks.values()),prep.stocks);
  const difference=edges.map(([a,b],i)=>Number(showFraction(field.read(a,b)))-prep.base[i]);
  const directed=loop.map(([a,b])=>{
    const i=edges.findIndex(([u,v])=>(u===a&&v===b)||(u===b&&v===a));
    return(a<b?1:-1)*difference[i];
  });
  assert.ok(directed.every(s=>s===directed[0]));
  for(let i=0;i<edges.length;i++)if(!loop.some(([u,v])=>(u===edges[i][0]&&v===edges[i][1])||(v===edges[i][0]&&u===edges[i][1])))assert.equal(difference[i],0);
  return{stock,coupling,direction,inverse,withheld,stocks:prep.stocks,chargeThirds:prep.q,
    base:prep.base,terms,shift:directed[0],gaussAtEveryStep:true,finalStocksRestored:true,
    coarsening:prep.coarsening};
}
const circuits=Object.fromEntries([1,2,3,4,5].map(s=>[String(s),circuit(s)]));
const sector=sectorWrite([1,0],kernel);
assert.ok(sector.inputs.every(([a,b])=>Math.abs(loads[a]-loads[b])<2));
assert.ok(sector.outputs.every(w=>Math.abs(loads[w[2]]-loads[w[3]])<2));
assert.equal([...sector.nativeContrast.entries()].length,0);
assert.equal([...sector.writtenContrast.entries()].length,0);

function density(n,theta,route,coherent){
  const shift=route.shift;
  const margin=3,r=n+2*margin,d=2*r,rho=new Float64Array(2*d*d);
  assert.ok(Math.abs(shift)<=margin);
  const cycle=edges.map(([a,b])=>loop.some(([u,v])=>u===a&&v===b)?1:loop.some(([u,v])=>u===b&&v===a)?-1:0);
  let sourceColumnApplications=0;
  // Execute the canonical coherent lift on every nonzero input word. Only the
  // source columns come from the native kernel; coherent path control is apparatus.
  // Field words stand for translated disjoint bumps, not sharp continuum eigenstates.
  function controlledWord(j,path,amplitude){
    const stocks=route.stocks.slice(),field=route.base.map((f,i)=>f+j*cycle[i]);
    let multiplier=1;
    if(path===1)for(const {a,b}of route.terms){
      const native=materialTerms(kernel,'exchange',stocks[a],stocks[b]);
      assert.equal(native.length,1);
      const term=native[0];
      const change=route.coupling==='native'?term.changeThirds:route.chargeThirds[term.left]-route.chargeThirds[stocks[a]];
      const index=edges.findIndex(([u,v])=>(u===a&&v===b)||(u===b&&v===a));
      field[index]+=(a<b?1:-1)*change;
      stocks[a]=term.left;stocks[b]=term.right;
      multiplier*=term.amplitudeHalves/2;sourceColumnApplications++;
    }
    assert.deepEqual(stocks,route.stocks);
    const circulation=field[0]-route.base[0];
    assert.ok(field.every((f,i)=>f===route.base[i]+circulation*cycle[i]));
    assert.ok(circulation+margin>=0&&circulation+margin<r);
    return{index:path*r+margin+circulation,amplitude:amplitude.map(v=>v*multiplier)};
  }
  const putKet=ket=>{
    for(let i=0;i<d;i++)for(let j=0;j<d;j++){
      const a=ket[i],b=ket[j],k=2*(i*d+j);
      rho[k]+=a[0]*b[0]+a[1]*b[1];rho[k+1]+=a[1]*b[0]-a[0]*b[1];
    }
  };
  const ket=()=>Array.from({length:d},()=>[0,0]);
  if(coherent){
    const v=ket();for(let j=0;j<n;j++){
      const a=[Math.cos(j*theta)/Math.sqrt(2*n),Math.sin(j*theta)/Math.sqrt(2*n)];
      for(const path of [0,1]){
        const word=controlledWord(j,path,a);v[word.index]=word.amplitude;
      }
    }putKet(v);
  }else for(let j=0;j<n;j++){
    const v=ket();for(const path of [0,1]){
      const word=controlledWord(j,path,[1/Math.sqrt(2*n),0]);v[word.index]=word.amplitude;
    }putKet(v);
  }
  return{rho,r,sourceColumnApplications,fieldBasis:Array.from({length:r},(_,j)=>j-margin)};
}
function panel(id,route,theta,{n=8,coherent=true,admitted=true}={}){
  const {rho,r,fieldBasis,sourceColumnApplications}=density(n,theta,route,coherent);
  const prior=[{sequence:0,operation:'commissioned-source',id,circuit:route,
    fieldReference:{terms:n,theta,coherent,storageBasis:fieldBasis,periodicIdentification:false,
      noncompactEmbedding:'normalized square bumps sqrt(2) on [j,j+1/2); fixed normalized spectator on other cycle coordinates'},
    controller:'commissioned coherent lift of park versus native circuit; independent certified weak-pair pointer',
    coherentLift:{nativeColumnApplications:sourceColumnApplications,
      phaseConvention:'each native exchange column has real amplitude +1; one common program control phase; neutral cohort calibrates it'}}];
  const prepared=instrument.prepare(rho,{referenceDim:r,journal:prior});
  const preparedJS=jsInstrument.prepare(rho,{referenceDim:r,journal:prior});
  const cohorts=[];
  // exp(-i alpha P_0) multiplies <psi|T psi> by exp(+i alpha).
  // Alpha=-pi/2 therefore converts its imaginary part into the measured X mean.
  for(const[quadrature,alpha]of [['real',0],['imaginary',-Math.PI/2]]){
    const state=instrument.phase(prepared,'flux',alpha),stateJS=jsInstrument.phase(preparedJS,'flux',alpha);
    const branches=instrument.read(state,'phase',{admitted,reason:admitted?null:'coherent pointer not booked'});
    const jsBranches=jsInstrument.read(stateJS,'phase',{admitted,reason:admitted?null:'coherent pointer not booked'});
    const copy=branches.map((b,i)=>{
      matrixClose(b.state.density,jsBranches[i].state.density);
      assert.deepEqual(b.state.journal.slice(0,-1),prepared.journal);
      return{outcome:b.outcome,probability:b.probability,density:Array.from(b.state.density),journal:b.state.journal};
    });
    close(sum(copy.map(b=>b.probability)),1);
    if(!admitted)matrixClose(branches[2].state.density,state.density);
    cohorts.push({quadrature,analyzerPhase:alpha,probabilities:copy.map(b=>[b.outcome,b.probability])});
    raw.push({id,quadrature,referenceDim:r,initialDensity:Array.from(rho),branches:copy});
  }
  const z=cohorts.map(c=>1-2*c.probabilities[0][1]);
  const v=coherent?(n-Math.abs(route.shift))/n:route.shift===0?1:0;
  if(admitted){close(z[0],v*Math.cos(-route.shift*theta));close(z[1],v*Math.sin(-route.shift*theta));}
  const record={id,theta,n,coherent,admitted,circuit:route,referenceDim:r,cohorts,
    observedCharacter:admitted?z:null,expectedVisibility:v,sourceColumnApplications};
  records.push(record);return record;
}
const training={};
for(const s of [1,2,3,4,5])training[s]=Array.from({length:9},(_,j)=>panel(`training-stock${s}-${j}`,circuits[s],j*Math.PI/4));
function infer(cohorts){
  const observations=cohorts.map(c=>({theta:c.theta,z:c.probabilities.map(q=>1-2*q[0][1])}));
  const angles=observations.map(o=>Math.atan2(o.z[1],o.z[0]));
  let total=0;for(let j=1;j<angles.length;j++){
    let d=angles[j]-angles[j-1];while(d>Math.PI)d-=2*Math.PI;while(d< -Math.PI)d+=2*Math.PI;total+=d;
  }
  const frequency=total/(observations.at(-1).theta-observations[0].theta);
  const visibility=Math.hypot(...observations[0].z);
  return{frequency,visibility,phaseRangePerStepBound:'strictly less than pi; |frequency| < 4'};
}
const inferred=Object.fromEntries(Object.entries(training).map(([key,cohorts])=>[key,
  infer(cohorts.map(c=>({theta:c.theta,probabilities:c.cohorts.map(q=>q.probabilities)})))]));
const electronCycle=2*Math.PI/Math.abs(inferred[5].frequency);
assert.ok(training[1].every(r=>Math.abs(r.theta-electronCycle)>1e-10));
const held=[1,2,3,4,5].map(s=>panel(`held-stock${s}`,circuits[s],electronCycle));
for(const p of held){
  const fit=inferred[p.circuit.stock],expected=[Math.cos(fit.frequency*electronCycle),Math.sin(fit.frequency*electronCycle)];
  matrixClose(p.observedCharacter.map(v=>v/fit.visibility),expected);
}
const controls=[
  panel('reverse-colour',circuit(1,{direction:-1}),electronCycle),
  panel('inverse-colour',circuit(1,{inverse:true}),electronCycle),
  panel('withheld-colour',circuit(1,{withheld:true}),electronCycle),
  panel('dephased-field',circuits[1],electronCycle,{coherent:false}),
  panel('sixteen-term-reference',circuits[1],electronCycle,{n:16}),
  panel('whole-colour-coupling',circuit(1,{coupling:'whole-colour'}),electronCycle),
  panel('refused-colour',circuits[1],electronCycle,{admitted:false}),
];
// Full native primitive columns equal colour-labelled stock transport plus Abelian translations.
// The equality is an operational equivalence and is not scored as a failed source detector.
let matchedColumns=0;
for(const operation of ['repair','exchange','withhold'])for(let a=0;a<7;a++)for(let b=0;b<7;b++){
  for(const t of materialTerms(kernel,operation,a,b)){
    assert.equal(t.changeThirds,charges[t.left]-charges[a]);
    assert.equal(charges[t.left]+charges[t.right],charges[a]+charges[b]);matchedColumns++;
  }
}
mkdirSync(resolve(output),{recursive:true});
const rawBytes=Buffer.from(JSON.stringify({schema:'oph-row12-full-branches-v1',records:raw}));
const compressed=gzipSync(rawBytes,{level:9});
writeFileSync(resolve(output,'branches.json.gz'),compressed);
const result={schema:'oph-row12-character-v1',sources:{repository:'muellerberndt/large-defect-collider',
  baseCommit:execFileSync('git',['rev-parse','HEAD'],{cwd:ROOT,encoding:'utf8'}).trim(),sha256:hashes},
  protocol:{path:'science/row12_character/PROTOCOL.md',sha256:hashes['science/row12_character/PROTOCOL.md']},
  carrier:{kind:'one prepared native cell',edges,loop,observer:'cell owner; pointer compares ports 0,1,7; compensators 2,3,4'},
  nativeChargeThirds:charges,codeAttachment:{pointer:'certified weak pair',colourSectorInputs:sector.inputs.length,
    colourSectorOutputs:sector.outputs.length,nativeStrictContrastRank:0,echoedStrictQueryRank:0,
    consequence:'The existing weak-pair code cannot be relabelled as the colour source.'},
  decoder:{sourceLabelsSupplied:false,sourceChargesSupplied:false,inferred,electronCycle},
  inferredRatios:[1,2,3].map(s=>Math.abs(inferred[s].frequency/inferred[5].frequency)),
  equivalence:{matchedPrimitiveBranches:matchedColumns,scope:'all 49 stock pairs, three operations, arbitrary incoming flux; same complex amplitudes and collars',
    interpretation:'Colour-labelled matter with Abelian electric translation has the same complete instrument maps.'},
  records,counts:{panels:records.length,reads:raw.length,branches:raw.reduce((s,r)=>s+r.branches.length,0),
    coherentLiftNativeColumnApplications:sum(records.map(r=>r.sourceColumnApplications))},
  branchArtifact:{file:'branches.json.gz',compressedSha256:sha(compressed),uncompressedSha256:sha(rawBytes),
    uncompressedBytes:rawBytes.length,compressedBytes:compressed.length},
  assessment:{observableFractionalCharacter:true,fullNativePrimitiveMapEquivalence:true,
    sourceAncestry:'Separate exact source reconstruction is required; a compiled table is not evidence of arbitrary fitting.',
    sourceChargeTableInputToRuntime:true,coherentControllerCommissioned:true,
    FourierReferenceCommissioned:true,physicalObservation:false,fullAcceptanceReady:'requires independent source and criterion audit',
    criterionBoundary:'Measured fractional character is established for a prepared native colour stock; the charge ratio ancestry and the criterion-equivalent observable scope are evaluated in the owning row.'}};
writeFileSync(resolve(output,'receipt.json'),JSON.stringify(result,null,2)+'\n');
console.log(JSON.stringify({counts:result.counts,inferred,inferredRatios:result.inferredRatios,
  electronCycle,held:held.map(r=>({stock:r.circuit.stock,character:r.observedCharacter,visibility:r.expectedVisibility})),
  controls:controls.map(r=>({id:r.id,character:r.observedCharacter})),branchArtifact:result.branchArtifact,
  assessment:result.assessment},null,2));
