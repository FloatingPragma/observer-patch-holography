// Verify the released chart, then replay each supplied itinerary with the Collider.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve, join} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {parseArgs} from 'node:util';

const {values} = parseArgs({options:{archive:{type:'string'},ldc:{type:'string'},chart:{type:'boolean'}}});
const local = p=>fileURLToPath(new URL(p,import.meta.url));
const sha = bytes=>createHash('sha256').update(bytes).digest('hex');
const engine = join(resolve(values.ldc??local('../../../../../../../large-defect-collider')),'docs/LSS');
const release = join(values.archive,'level1');
const pins = JSON.parse(readFileSync(local('../../row_13/paired_release/replay.json')));
function pinned(path,expected) {
  const data=readFileSync(path);
  assert.equal(sha(data),expected,path);
  return data;
}
const manifest=JSON.parse(pinned(join(release,'manifest.json'),pins.level1_manifest_sha256));
const wasm=pinned(join(engine,'engine/lss.wasm'),pins.wasm_sha256);
const kernel=(await WebAssembly.instantiate(wasm)).instance.exports;
const reader=join(engine,'electric-field.js'), full=join(engine,'sphere-field.js');
pinned(reader,pins.electric_reader_sha256);
pinned(full,pins.sphere_field_sha256);
const {materialTerms,rational,showFraction}=await import(pathToFileURL(reader));
const {chartFromWiring,SphereField}=await import(pathToFileURL(full));
function input(name) {
  return pinned(join(release,'material',name),manifest.files['level1/material/'+name].sha256);
}
const back=input('reverse.u8'),rows=input('rows.u8'),nb=input('neighbors.u32');
const peers=Array.from(back,(_,i)=>nb.readUInt32LE(4*i));
const enrolled=Array.from(back,(t,i)=>Number(Boolean(
  (rows[48*Math.floor(i/3)+7]&(1<<(i%3))) && (rows[48*peers[i]+7]&(1<<t)))));
const chart=chartFromWiring({owners:manifest.owners,peers,back,enrolled});
const edges=Array.from(chart.seamA,(a,i)=>[a,chart.seamB[i]]);
assert.deepEqual([chart.owners.length,edges.length,chart.faces],[80,105,27]);
if(values.chart) {
  const digests=Object.fromEntries(Object.entries(pins).filter(([k])=>k.endsWith('_sha256')&&k!=='input_sha256'));
  console.log(JSON.stringify({digests,edges,owners:[...chart.owners],left:[...chart.left],right:[...chart.right],corners:[...chart.corners]}));
} else {
  const request=JSON.parse(readFileSync(0));
  // Changed-law checks keep the native stock columns and change only the
  // outward gain of a colour being sent into a vacancy.
  const [gain,den]=request.rawColour??[1,1];
  assert.ok(Number.isSafeInteger(gain)&&Number.isSafeInteger(den)&&den>0);
  const lookup=new Map(edges.map(([a,b],i)=>[a+','+b,i]));
  const sparse = x=>x.flatMap((v,i)=>v===0?[]:[[i,v]]);
  function read(f) {
    return [f.E,f.b].map(x=>x.flatMap((v,i)=>v===0n?[]:[[i,showFraction(rational(v,f.den))]]));
  }
  function run(labels,signs,dropLast=false) {
    const pos=request.stations;
    const stock=Array(manifest.owners).fill(0);
    labels.forEach((x,i)=>{stock[pos[i]]=x;});
    const start=[...stock];
    const field=new SphereField(chart), kicks=[], after=[];
    let swaps=0;
    const steps=request.routes[0].length-1;
    for(let t=0;t<=steps;t++) {
      const change=edges.map(()=>0);
      for(const [bank,direction] of signs.entries()) {
        if(direction===0||(dropLast&&t===steps)) continue;
        const given=request.routes[bank][t];
        const walk=direction>0?given:[...given].reverse();
        assert.equal(walk[0],pos[bank]);
        assert.equal(walk.at(-1),pos[bank]);
        for(let j=1;j<walk.length;j++) {
          const a=walk[j-1], b=walk[j];
          const index=lookup.get(Math.min(a,b)+','+Math.max(a,b));
          assert.ok(Number.isInteger(index));
          assert.equal(stock[b],0);
          assert.equal(stock[a],start[pos[bank]]);
          const column=materialTerms(kernel,'exchange',stock[a],stock[b]);
          assert.equal(column.length,1);
          const [term]=column;
          assert.deepEqual([term.left,term.right,term.amplitudeHalves],[stock[b],stock[a],2]);
          const colour=[1,2,3].includes(stock[a]);
          if(colour) assert.equal(term.changeThirds,-1);
          const d=(a<b?1:-1)*term.changeThirds*(colour?gain:den);
          field.kickSeam(index,rational(d,den));
          change[index]+=d;
          stock[a]=term.left; stock[b]=term.right;
          swaps++;
        }
        assert.deepEqual(stock,start);
      }
      kicks.push(sparse(change).map(([i,x])=>[i,den===1?x:showFraction(rational(x,den))]));
      if(t<steps) field.step();
      after.push(read(field));
    }
    assert.equal(after[steps].flat().length>0,dropLast);
    return {labels,signs,dropLast,swaps,kicks,after};
  }
  console.log(JSON.stringify(request.trials.map(trial=>run(...trial))));
}
