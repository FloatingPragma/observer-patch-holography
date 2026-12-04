import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {ElectricField,materialTerms,rational,showFraction} from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const bytes = f => readFileSync(new URL(f,import.meta.url));
const hash = v => createHash('sha256').update(v).digest('hex');
const raw = bytes('../../row_19/two-collar-source.json');
const base = JSON.parse(raw);
const wasm = bytes('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm');
assert.equal(hash(wasm),base.wasmSha256);
const i = process.argv.indexOf('--archive');
if (i >= 0) {
  const mounted = join(process.argv[i+1],'level202-r3000','manifest.json');
  const prior="./../../row_19/two_collar_source.mjs";
  execFileSync(process.execPath,[fileURLToPath(new URL(prior,import.meta.url)),'--manifest',mounted,'--verify']);
}
const k = (await WebAssembly.instantiate(wasm)).instance.exports;
const owners = base.ownerOffsetsInOrder.map(BigInt);
const edges = base.seamOffsetsInOrder.map(e=>e.map(BigInt));
const pairs = base.sourceGateways.map(g=>[BigInt(g.a),BigInt(g.b)]);
const fixed = base.identicalReadingsAtRelease;
const q = v => rational(...String(v).split('/').map(BigInt));
const sub = (a,b) => rational(a.n*b.d-b.n*a.d,a.d*b.d);
const index = word => 2*word[0]+word[1];
const words = [[0,0],[0,1],[1,0],[1,1]];
const bits = word => word.map(b=>b?2:-2);
const stock = bit => bit?[6,0]:[0,6];
const accept = t => t.left===4 && t.right===5;
const terms = w => materialTerms(k,'repair',...stock(w));
function make(word) {
  const stocks = new Map(owners.map((o,i)=>[o,fixed.stockReadings[i]]));
  const field = new ElectricField(edges,[owners.slice(0,6)],
    edges.map(([a,b],i)=>[a,b,q(fixed.signedSeams[i])]));
  pairs.forEach(([a,b],i)=>{
    const t = terms(word[i]).find(accept);
    const [left,right] = stock(word[i]);
    stocks.set(a,left); stocks.set(b,right);
    field.write(a,b,sub(field.read(a,b),q(t.changeThirds)));
  });
  return {field,stocks};
}
function balance(f,s) {
  owners.forEach(o=>assert.equal(showFraction(f.enclosed([o])),String(k.electric_charge_thirds(s.get(o)))));
}
function read({field:f,stocks:s}) {
  return {stocks:owners.map(o=>s.get(o)),seams:edges.map(e=>showFraction(f.read(...e)))};
}
function execute(input, mask, branches) {
  const x = make(input), {field:f,stocks:s} = x;
  balance(f,s);
  pairs.forEach(([a,b],i)=>{
    const t=f.compare(k,mask[i]?'exchange':'withhold',s,a,b,0);
    assert.deepEqual([t.term.left,t.term.right],stock(input[i]^mask[i]));
    assert.equal(t.term.amplitudeHalves,2);
    balance(f,s);
  });
  const afterBook = input.map((bit,i)=>bit^mask[i]);
  assert.deepEqual(read(x),read(make(afterBook)));
  const observed=pairs.map(([a,b],i)=>{
    const z=f.compare(k,'repair',s,a,b,branches[i]);
    balance(f,s);
    return {amplitudeSquaredOver4:z.term.amplitudeHalves**2,
      coin:z.term.coin,sign:z.term.collar,exit:[z.term.left,z.term.right],signedTransfer:z.term.changeThirds};
  });
  const accepted=observed.every(o=>o.exit[0]===4&&o.exit[1]===5);
  assert.deepEqual(observed.map(t=>t.sign),bits(afterBook));
  if(accepted){
    assert.deepEqual(read(x),{stocks:fixed.stockReadings,seams:fixed.signedSeams});
    f.step(q('1/3'));
    assert.deepEqual(read(x),{stocks:base.identicalReadingsAfterOneFaceStep.stockReadings,
      seams:base.identicalReadingsAfterOneFaceStep.signedSeams});
  }
  return {afterBook,accepted,observed};
}
const branchLabels=[0,1,2,3];
const branches=branchLabels.flatMap(a=>branchLabels.map(b=>[a,b]));
let checked=0;
const noReset=words.map(input=>{
  const bank=branches.map(choices=>execute(input,[0,0],choices));
  checked+=bank.length;
  assert.ok(bank.every(r=>r.observed.every(t=>t.amplitudeSquaredOver4===1)));
  const kept=bank.filter(r=>r.accepted);
  assert.equal(kept.length,4);
  assert.equal(new Set(kept.map(r=>r.observed.map(q=>q.coin).join(','))).size,4);
  return {input,branchCountsOutOf16:[16,kept.length],
    acceptedCoinPairs:kept.map(z=>z.observed.map(v=>v.coin)),
    acceptedChanges:kept[0].observed.map(v=>v.signedTransfer)};
});
// Independent strict native writes supply the two fair coins for a
// commissioned calibration. Their joint weights are factors of 1/2.
// No claim is made that the original scheduler performs this feedback.
const coinReference = [0,1].map(c=>terms(0).filter(t=>t.coin===c).reduce((s,t)=>s+t.amplitudeHalves**2,0));
assert.deepEqual(coinReference,[2,2]);
function reset(menu){
  return words.map(input=>{
    const counts=[0,0,0,0];
    for(const bits of menu) for(const branch of branches){
      const r=execute(input,bits,branch);
      checked++;
      if(r.accepted) counts[index(r.afterBook)]++;
    }
    return counts;
  });
}
const independent=reset(words);
const common=reset([[0,0],[1,1]]);
assert.deepEqual(independent,words.map(()=>[4,4,4,4]));
assert.deepEqual(common,[[4,0,0,4],[0,4,4,0],[0,4,4,0],[4,0,0,4]]);
const result={release:base.release,run:base.run,manifestSha256:base.runManifestSha256,
  mountedWiringReceiptSha256:hash(raw),wasmSha256:hash(wasm),births:base.sourceGateways,
  fullNativeBranchReplays:checked,wordOrder:words,noReset,
  screenedObserverInterface:'Matched two-sided exits. Late sharp stocks and signed fields coincide at release and after one measured step. Observer collar words are retained separately.',
  countsPerInteriorWord:[4,4,4,4],referenceUniquelyRequiredOnSameAreaAndVolume:['1/4','1/4','1/4','1/4'],
  biasedPreparationInAndOut:{weights:['3/8','1/8','1/8','3/8'],pairTransferScoreDifference:'log(3) in the direction from an agreement word to a disagreement word'},
  resetPositiveControl:{fairNativeCoinSquaredWeightsOutOf4:coinReference,countsAfterTwoIndependentCoins:independent,
    countsAfterOneCommonCoin:common,scope:'Two independent strict reference writes and a commissioned conditional exchange or hold. Not autonomous native equilibration or an area calibration.'}
};
const out=JSON.stringify(result,null,2)+'\n';
if(process.argv.includes('--verify')){
  assert.equal(out,bytes('selected-reference.json').toString());
  console.log('Verified native completion selection, nonuniform reference control and two-bit reset.');
}else process.stdout.write(out);
