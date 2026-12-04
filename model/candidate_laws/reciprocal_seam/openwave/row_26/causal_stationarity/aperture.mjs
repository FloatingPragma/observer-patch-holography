import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {ElectricField, materialTerms, rational, showFraction} from '../../../../../../../large-defect-collider/docs/LSS/electric-field.js';

const file = (path) => readFileSync(new URL(path,import.meta.url));
const base = JSON.parse(file('../../row_19/two-collar-source.json'));
const bytes = file('../../../../../../../large-defect-collider/docs/LSS/engine/lss.wasm');
const hash = (bytes) => createHash('sha256').update(bytes).digest('hex');
assert.equal(hash(bytes),base.wasmSha256);
const iArchive=process.argv.indexOf('--archive');
if (iArchive>=0) {
  process.stderr.write(execFileSync(process.execPath,[fileURLToPath(new URL('../../row_19/two_collar_source.mjs',import.meta.url)),
    '--manifest',join(process.argv[iArchive+1],'level202-r3000','manifest.json'),'--verify']));
}
const kernel=(await WebAssembly.instantiate(bytes)).instance.exports;
const owners=base.ownerOffsetsInOrder.map(BigInt);
const edges=base.seamOffsetsInOrder.map(e=>e.map(BigInt));
const face=owners.slice(0,6);
const sites=base.sourceGateways.map(({a,b})=>[BigInt(a),BigInt(b)]);
const q=(v)=>rational(...String(v).split('/').map(BigInt));
const minus=(a,b)=>rational(a.n*b.d-b.n*a.d,a.d*b.d);
const negate=(a)=>rational(-a.n,a.d);
const h=q('1/3');
const flip=(values,rev)=>rev?[...values].reverse():values;
const canonical=base.identicalReadingsAtRelease.signedSeams;
const restored=lambda=>new ElectricField(edges,[flip(face,lambda)],edges.map(([a,b],i)=>[a,b,q(canonical[i])]));

function chargeMatch(f,m) {
  for (const x of owners) assert.deepEqual(f.enclosed([x]),q(kernel.electric_charge_thirds(m.get(x))));
}
const inventory = ()=>new Map(owners.map((x,i)=>[x,base.identicalReadingsAtRelease.stockReadings[i]]));
const shots=[];
const settings=[
  {send:[face[5],face[0]],read:[face[2],face[3]]},
  {send:[face[2],face[3]],read:[face[5],face[0]]},
];
function readout(field,stocks,setting) {
  const [send,receive]=[setting.send,setting.read];
  const snapshot=edges.map(([a,b])=>[a,b,field.read(a,b)]);
  const probe=new ElectricField(edges,[face],snapshot);
  const sham=new ElectricField(edges,[face],snapshot);
  const trial=new Map(stocks);
  const stroke=probe.compare(kernel,'exchange',trial,...send,0);
  chargeMatch(probe,trial);
  assert.notEqual(stroke.term.changeThirds,0);
  const r=[];
  for (let step=0;step<=2;step++) {
    const a=probe.read(...receive),b=sham.read(...receive);
    const da=minus(a,b);
    assert.equal(showFraction(minus(probe.read(...[...receive].reverse()),sham.read(...[...receive].reverse()))),showFraction(negate(da)));
    r.push({step,stroke:showFraction(a),sham:showFraction(b),contrast:showFraction(da)});
    if(step<2){probe.step(h);sham.step(h);}
  }
  assert.equal(r[0].contrast,'0');
  assert.notEqual(r[1].contrast,'0');
  return {launch:send.map(Number),receive:receive.map(Number),current:stroke.term.changeThirds,records:r};
}
for (const signs of base.words) {
  for (const c0 of [0,1]) for (const c1 of [0,1]) {
    const coins=[c0,c1];
    const f=restored(false), m=inventory();
    const terms=sites.map(([a,b],i)=>{
      const incoming=signs[i]>0?[6,0]:[0,6];
      m.set(a,incoming[0]);m.set(b,incoming[1]);
      const columns=materialTerms(kernel,'repair',...incoming);
      const idx=columns.findIndex(t=>t.left===4&&t.right===5&&t.coin===coins[i]);
      assert(idx>=0);
      const t=columns[idx];
      const local=materialTerms(kernel,'repair',...incoming.toReversed()).find(
        x=>x.left===5&&x.right===4&&x.coin===coins[i]);
      assert(local);
      assert.equal(t.collar,-local.collar);
      assert.equal(t.changeThirds+local.changeThirds,0);
      assert.equal(Math.abs(t.amplitudeHalves),Math.abs(local.amplitudeHalves));
      assert.equal(t.amplitudeHalves**2,1);
      f.write(a,b,minus(f.read(a,b),q(t.changeThirds)));
      return idx;
    });
    chargeMatch(f,m);
    const localCopies=sites.map(([a,b],i)=>{
      const {term,outward,peer}=f.compare(kernel,'repair',m,a,b,terms[i]);
      assert.deepEqual(outward,negate(peer));
      assert.equal(term.collar,signs[i]);
      assert.equal(term.coin,coins[i]);
      return {owners:[Number(a),Number(b)],bothSignedCollarRecords:[term.collar,-term.collar],coin:term.coin,
        bothElectricRecords:[showFraction(outward),showFraction(peer)]};
    });
    chargeMatch(f,m);
    assert.deepEqual([...m.values()], [...inventory().values()]);
    assert.deepEqual(edges.map(e=>showFraction(f.read(...e))),canonical);
    const probes=settings.map(setting=>readout(f,m,setting));
    shots.push({word:signs,completionCoins:coins,weight:'1/16 given input word',localCopies,probes});
  }
}
const probes=shots[0].probes;
for (const s of shots) assert.deepEqual(s.probes,probes);
const count=base.words.map(w=>shots.filter(s=>String(s.word)===String(w)).length);
assert.deepEqual(count,[4,4,4,4]);
const orientations=[restored(false),restored(true)];
for(let step=0;step<=2;step++){
  const [a,b]=orientations;
  for(const e of edges) assert.deepEqual(a.read(...e),b.read(...e));
  assert.deepEqual(a.faces.values().next().value.magnetic,negate(b.faces.values().next().value.magnetic));
  a.step(h);b.step(h);
}
const prep=[.375,.125,.125,.375];
const entropyDeficit=Math.log(4)+prep.reduce((s,p)=>s+p*Math.log(p),0);
const result={
  release:base.release,run:base.run,runManifestSha256:base.runManifestSha256,
  cameraSha256:base.cameraSha256,wasmSha256:base.wasmSha256,
  evidenceSourceSha256:hash(file('../../row_19/two-collar-source.json')),
  bothBirthsMatchedHeraldProbability:'1/4 in each incoming word',recordedCompletionsPerWord:count,
  physicalCalibration:'none for area, volume or elapsed proper time',
  recordEquilibrium:{capacityMatchedWords:Math.log(16),edgeTermGivenAnyWord:Math.log(4),entropyDeficitAtThreeQuartersAgreement:entropyDeficit,
    entropyIncreaseSlopeForWeakerAgreementAtThreeQuarters:Math.log(3)},
  twoLaunchControls:probes,
  orientationNormalization:'same physical seam reads, opposite signed face circulation under reversed chart',
  matchingReads:shots.map(({probes,...rest})=>rest),
};
const output=JSON.stringify(result,null,2)+'\n';
if(process.argv.includes('--verify')){
  assert.equal(output,file('aperture.json').toString());
  console.log('Verified 16 matched two-ended completions and two separate active boundary launches.');
}else process.stdout.write(output);
