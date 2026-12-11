// Sharp electric-work comparisons on copies of one prepared colour singlet.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options:{ldc:{type:'string'},write:{type:'boolean'}}});
const local = name => new URL(name,import.meta.url);
const hash = bytes => createHash('sha256').update(bytes).digest('hex');
const ldc = resolve(values.ldc ?? fileURLToPath(local('../../../../../../../large-defect-collider/')));
const wasm = readFileSync(resolve(ldc,'docs/LSS/engine/lss.wasm'));
const reader = resolve(ldc,'docs/LSS/electric-field.js');
assert.equal(hash(wasm),'2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
assert.equal(hash(readFileSync(reader)),'6ce1b645705dfc526f1aaf113cae019658b14aa7c821b0f57c1e810334f434c6');
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {materialTerms} = await import(pathToFileURL(reader));
const chart = readFileSync(local('../../row_02/charged_recoil_grating/closed-enrollment.json'));
const enrol = JSON.parse(chart);
const manifest = readFileSync(local('../../../runs/level202-r7904/manifest.json'));
assert.equal(hash(manifest),enrol.manifest_sha256);
const gates = enrol.oriented_gates_owner_peer_slots_rank_receipts_flux.slice(0,10);
const owners = gates.map(g => g[0]);
assert.equal(new Set(owners).size,10);
assert.ok(gates.every((g,i) => g[1] === owners[(i+1)%10]));
const source = JSON.parse(readFileSync(local('readings.json')));
assert.equal(source.manifest_sha256,enrol.manifest_sha256);
assert.deepEqual(owners.slice(0,8),source.apertures.flat());
const colours=[1,2,3];
function epsilon(a,b,c) {
  if (new Set([a,b,c]).size !== 3) return 0;
  return (b === a%3+1) ? 1 : -1;
}
function grouped(word) {
  const [a,b,c,d,e,f] = word;
  let coefficient=0;
  for (const i of colours) for (const j of colours) for (const k of colours)
    coefficient += epsilon(i,j,k)*epsilon(i,a,b)*epsilon(j,c,d)*epsilon(k,e,f);
  return coefficient;
}
const words = Array.from({length:3**6}, (_,i) => Array.from({length:6}, (_,j) => 1 + Math.floor(i/3**j)%3));
const norm = vector => vector.reduce((n,x) => n+x*x,0);
const amplitudes=words.map(grouped);
const fragments=words.map(([a,b,c,d,e,f]) => epsilon(a,b,c)*epsilon(d,e,f));
const dot=amplitudes.reduce((n,x,i) => n+x*fragments[i],0);
assert.deepEqual([norm(amplitudes),norm(fragments)],[48,36]);
// An inclusive one-site detector can choose any colour basis at any of the six sites.
// Trace the other five colours literally for both preparations before comparing rates.
function oneSiteReadings(vector) {
  return Array.from({length:6},(_,site) => {
    const matrix=Array.from({length:3},()=>[0,0,0]);
    for(const [i,word] of words.entries()) for(const other of colours) {
      const j=i+(other-word[site])*3**site;
      matrix[word[site]-1][other-1]+=vector[i]*vector[j];
    }
    const denominator=norm(vector);
    assert.deepEqual(matrix,[[denominator/3,0,0],[0,denominator/3,0],[0,0,denominator/3]]);
    return matrix;
  });
}
const inclusive = {grouped_numerators:oneSiteReadings(amplitudes),grouped_denominator:norm(amplitudes),
  fragments_numerators:oneSiteReadings(fragments),fragments_denominator:norm(fragments)};
const comparisons=[];
function swap(stocks,flux,i) {
  const terms=materialTerms(kernel,'exchange',stocks[i],stocks[i+1]);
  assert.equal(terms.length,1);
  const [term]=terms;
  assert.deepEqual([term.collar,term.amplitudeHalves],[null,2]);
  stocks[i]=term.left; stocks[i+1]=term.right; flux[i]+=term.changeThirds;
}

const wordKey = (stocks, flux) => stocks.join(',') + '/' + flux.join(',');
function chargeProfile(stocks) {
  let flux=0;
  return stocks.map((stock) => flux+=kernel.electric_charge_thirds(stock));
}

function parityReadings(arms) {
  const support = new Map(arms.map(({stocks,flux,amp}) => [wordKey(stocks,flux),amp]));
  assert.equal(support.size,arms.length);
  const weight=norm([...support.values()]);
  const oddNumerators=[];
  for (let bond=0; bond<9; bond++) {
    let overlap=0;
    for (const {stocks,flux,amp} of arms) {
      const moved=[...stocks], field=[...flux];
      swap(moved,field,bond);
      overlap+=amp*(support.get(wordKey(moved,field)) ?? 0);
    }
    oddNumerators.push(weight-overlap);
  }
  return {odd_numerators:oddNumerators,denominator:2*weight};
}

function clicks(label, numerator, denominator) {
  const offered=65536;
  const bytes=createHash('shake256',{outputLength:4*(offered+128)})
    .update('oph.breakup.odd.v1/'+label).digest();
  const limit=2**32-2**32%denominator;
  let seen=0, odd=0;
  for (let i=0; seen<offered; i+=4) {
    const draw=bytes.readUInt32LE(i);
    if (draw>=limit) continue;
    odd+=Number(draw%denominator<numerator);
    seen++;
  }
  return {offered,odd};
}

const sum = values => values.reduce((total,x) => total+x,0);
const contrast = stocks => sum(stocks.slice(1).map((s,i) => (Number(s!==0)-Number(stocks[i]!==0))**2));
const contactComparisons=[];
for (const weakLeft of [0,1,2]) for (const weakRight of [5,6,7]) {
  for (const cut of [3,4,5]) {
    const entry={lower_sites:[weakLeft,weakRight],cut,arms:{}};
    for (const [name,vector] of [['grouped',amplitudes],['fragments',fragments]]) {
      const before=[],after=[];
      let electricChange,contrastChange;
      for (const [index,word] of words.entries()) {
        const amp=vector[index];
        if (!amp) continue;
        const fill=[...word];
        const stocks=owners.map((_,i)=> i>=8 ? 0 : (i===weakLeft || i===weakRight ? 5 : fill.shift()));
        const flux=chargeProfile(stocks);
        before.push({stocks,flux,amp});
        const moved=[...stocks], field=[...flux];
        for (let site=7;site>=cut;site--) swap(moved,field,site);
        assert.deepEqual(field,chargeProfile(moved));
        const de=norm(field)-norm(flux), dc=contrast(moved)-contrast(stocks);
        if (electricChange!==undefined) assert.deepEqual([de,dc],[electricChange,contrastChange]);
        electricChange=de; contrastChange=dc;
        after.push({stocks:moved,flux:field,amp});
      }
      const a=parityReadings(before),b=parityReadings(after);
      const den=a.denominator;
      assert.equal(den,b.denominator);
      assert.deepEqual(b.odd_numerators.slice(cut-1,cut+1),[den/2,den/2]);
      const change=sum(b.odd_numerators)-sum(a.odd_numerators);
      assert.equal(change,den-a.odd_numerators[cut-1]);
      assert.deepEqual([electricChange,contrastChange],[cut===4 ? 0 : 1,2]);
      const read={before:a.odd_numerators,after:b.odd_numerators,denominator:den,
        change_odd_numerator:change,change_electric_times_18:electricChange,change_squared_load_contrast:contrastChange};
      if (cut===4) {
        assert.equal(3*change, name==='grouped' ? 0 : 2*den);
        if (weakLeft===0 && weakRight===5) {
          read.odd_clicks={
            before:clicks(name+'/before',a.odd_numerators[3],den),
            after_left:clicks(name+'/left',b.odd_numerators[3],den),
            after_right:clicks(name+'/right',b.odd_numerators[4],den),
          };
        }
      }
      entry.arms[name]=read;
    }
    contactComparisons.push(entry);
  }
}

const column = (stocks, i) => kernel.electric_charge_thirds(stocks[i]);
for (const weakLeft of [0,1,2]) for (const weakRight of [5,6,7]) {
  for (const cut of [3,4,5]) for (const width of [1,2]) {
    let reading;
    for (const [idx,word] of words.entries()) {
      // Include every arm of both the grouped and two-fragment preparations.
      if (!amplitudes[idx] && !fragments[idx]) continue;
      const coloursHere=[...word];
      const input=owners.map((_,i) => i>=8 ? 0 : (i===weakLeft || i===weakRight ? 5 : coloursHere.shift()));
      let prefix=0;
      const initial=input.map((_,i) => prefix+=column(input,i));
      assert.equal(initial[9],0);
      const stocks=[...input], flux=[...initial], tour=[];
      for (let gap=0; gap<width; gap++) {
        for (let site=7+gap; site>=cut+gap; site--) {
          tour.push(site);
          swap(stocks,flux,site);
        }
      }
      assert.deepEqual(stocks,[...input.slice(0,cut),...Array(width).fill(0),...input.slice(cut,8),...Array(2-width).fill(0)]);
      prefix=0;
      assert.deepEqual(flux,stocks.map((_,i) => prefix+=column(stocks,i)));
      const current={left_cut_thirds:initial[cut-1], before:initial, after:[...flux], work_times_18:norm(flux)-norm(initial)};
      if (reading) assert.deepEqual(current,reading); else reading=current;
      for (const site of tour.reverse()) swap(stocks,flux,site);
      assert.deepEqual(stocks,input); assert.deepEqual(flux,initial);
    }
    assert.equal(reading.work_times_18,width*reading.left_cut_thirds**2);
    comparisons.push({lower_sites:[weakLeft,weakRight],cut,width,...reading});
  }
}
const result={release:JSON.parse(manifest).release,manifest_sha256:hash(manifest),enrollment_sha256:hash(chart),
  protocol_sha256:hash(readFileSync(local('BREAKUP_PROTOCOL.md'))),
  contact_protocol_sha256:hash(readFileSync(local('CONTACT_PROTOCOL.md'))),one_gap_material:contactComparisons,kernel_sha256:hash(wasm),owners,
  work_unit:'sum of squared oriented seam readings in e/3, divided by 18. Each seam is counted once.',
  fragment_overlap:{dot,grouped_norm_squared:norm(amplitudes),fragments_norm_squared:norm(fragments),
    joint_two_singlet_probability:[dot**2,norm(amplitudes)*norm(fragments)]},inclusive,comparisons};
const data=JSON.stringify(result,null,2)+'\n';
if(values.write) writeFileSync(local('breakup.json'),data); else assert.equal(data,readFileSync(local('breakup.json'),'utf8'));
console.log('Checked',comparisons.length,'gap tours and inverses. One-gap works in eighteenth units:',comparisons.filter(r=>r.width===1).slice(0,3).map(r=>r.work_times_18),'Two-singlet overlap:',result.fragment_overlap);
