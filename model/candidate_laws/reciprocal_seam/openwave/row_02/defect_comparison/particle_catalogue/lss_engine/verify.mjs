/* Compare WebAssembly against the native CLI and the independent registered readouts. */
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';

const [wasmPath, patchesPath, collisionPath, binPath = 'target/release/lss'] = process.argv.slice(2);
if (!collisionPath) throw Error('Usage: node verify.mjs module.wasm propagation-patches.json collision-laws.json [native-runner]');
const bytes = readFileSync(wasmPath);
const mod = new WebAssembly.Module(bytes);
assert.deepEqual(WebAssembly.Module.imports(mod), []);
const w = new WebAssembly.Instance(mod).exports;
assert.equal(w.abi_version(), 1);
const raw = readFileSync(patchesPath);
const digest = createHash('sha256').update(raw).digest('hex');
const boards = JSON.parse(raw).boards;
const names = ['initial','create','move','hold','split','fuse','decay','close'];
const protocols = ['travel','park','sustain','split','fuse','decay'];
const close = (a,b) => assert.ok(Number.isFinite(a) && Math.abs(a-b)<1e-10*Math.max(1,Math.abs(b)), `${a} ≠ ${b}`);
let paritySnapshots=0, ensembleSnapshots=0, maxResidual=0, checkedCuts=0;
for (const [board, patch] of Object.entries(boards)) {
  const nodes=patch.nodes.map(n=>n.offset);
  const ids=new Map(nodes.map((station,i)=>[station,i]));
  const nativeEdges=patch.edges.map(edge=>edge.map(n=>ids.get(n)));
  assert.equal(w.reset_graph(ids.size),0);
  nativeEdges.forEach(([a,b],i)=>assert.equal(w.add_edge(a,b),i));
  patch.path.forEach(n=>assert.equal(w.path_push(ids.get(n)),0));
  const pocket=[ids.get(patch.center),...nativeEdges.filter(e=>e.includes(ids.get(patch.center))).map(e=>e.find(n=>n!==ids.get(patch.center)))];
  const shell=(node,radius)=>{
    let seen=new Set([node]);
    for(let i=0;i<radius;i++) {
      const next=new Set(seen);
      for(const [a,b] of nativeEdges){if(seen.has(a))next.add(b);if(seen.has(b))next.add(a);}
      seen=next;
    }
    return [...seen];
  };
  const observedRims = [];
  const degree=nodes.map((_n,i)=>nativeEdges.filter(e=>e.includes(i)).length);
  for(let i=0;i<nodes.length;i++)for(let radius=0;radius<=2;radius++){
    const region=shell(i,radius);
    if(region.every(n=>degree[n]===3)) observedRims.push(region);
  }
  for(const [mode,label] of protocols.entries()){
    const report=execFileSync(resolve(binPath),['--board',board,'--protocol',label,'--holds','4'],{encoding:'utf8'}).trim().split('\n').map(JSON.parse);
    assert.equal(w.select_protocol(mode,4),report.length-1);
    for (const row of report) {
      if(row.step) assert.equal(w.step(),names.indexOf(row.event));
      assert.equal(row.patch_sha256,digest);
      assert.equal(w.step_no(),row.step);assert.equal(w.flip_count(),row.flip_count);
      const odd=nodes.filter((_n,i)=>w.q(i));
      assert.deepEqual(odd,row.odd_offsets);
      assert.deepEqual(patch.edges.filter((_e,i)=>w.edge_active(i)),row.active_edges);
      assert.deepEqual(w.event_edge()<0?null:patch.edges[w.event_edge()],row.flipped_edge);
      if(mode<2) {
        const stored=patch.validation.endpoints_by_phase[row.step];
        assert.deepEqual([...odd].sort((a,b)=>a-b),[...(mode?stored.parked_endpoints:stored.active_endpoints)].sort((a,b)=>a-b));
      }
      w.region_clear();pocket.forEach(n=>w.region_set(n,1));
      assert.equal(w.cut_count(),row.cut_count);assert.equal(w.cut_parity(),row.cut_parity);
      assert.equal(w.enclosed_count(),row.enclosed_count);
      for (const region of observedRims) {
        w.region_clear();region.forEach(n=>w.region_set(n,1));
        assert.equal(w.cut_parity(),w.enclosed_parity());
        checkedCuts++;
      }
      paritySnapshots++;
    }
    assert.equal(w.step(),-1);w.restart();assert.equal(w.odd_count(),0);
  }
  for(const seed of [0,87,4294967295])for(const [mode,label] of ['gas','plasma'].entries()){
    const out=execFileSync(resolve(binPath),['--board',board,'--protocol',label,'--steps','35','--pairs','8','--seed',String(seed)],{encoding:'utf8'}).trim().split('\n').map(JSON.parse);
    assert.equal(w.ensemble_init(mode,seed,8),0);
    for(const row of out){
      if(row.sweep)assert.equal(w.ensemble_step(),row.sweep);
      assert.equal(row.patch_sha256,digest);
      assert.deepEqual(nodes.map((n,i)=>[n,w.ensemble_cell(i)]).filter(([,q])=>q!==0),row.occupied);
      for (const key of ['attempts','accepted','idle','blocked','rejected','net_charge','last_status']) {
        assert.equal(w['ensemble_'+key](),row[key]);
      }
      const offset=(i)=>i<0?null:nodes[i];
      assert.equal(offset(w.ensemble_last_from()),row.last_from);assert.equal(offset(w.ensemble_last_to()),row.last_to);
      assert.equal(w.ensemble_count(),row.carriers);assert.equal(row.carriers,16);assert.equal(row.net_charge,0);
      close(w.ensemble_energy(),row.energy);close(w.ensemble_residual(),row.residual);
      assert.ok(row.residual<1e-10);
      for(const [i,v] of row.potential.entries())close(w.ensemble_potential(i),v);
      maxResidual=Math.max(maxResidual,row.residual);ensembleSnapshots++;
    }
  }
}
const collision=JSON.parse(readFileSync(collisionPath)).laws;
for (const [setting, probabilities] of Object.entries(collision)){
  const [mode,pair,left,right]=setting.split('/');
  const args=[['service','withhold','strict_control'].indexOf(mode), ['original','encounter'].indexOf(pair), ['X','Z'].indexOf(left), ['X','Z'].indexOf(right)];
  for(const [i,p] of probabilities.entries())assert.equal(w.native_pair_quarters(...args,i)/4,p);
}
for(let a=0;a<=2;a++)for(let b=0;b<=2;b++)for(let enrolled=0;enrolled<=1;enrolled++){
  const strict=Math.abs(a-b)===2 && !!enrolled;
  assert.equal(w.native_service_kind(a,b,enrolled),enrolled?(strict?2:1):0);
  assert.equal(w.native_service_after(a,b,enrolled,0),strict?1:a);
  assert.equal(w.native_service_after(a,b,enrolled,1),strict?1:b);
}
console.log(JSON.stringify({parity_snapshots:paritySnapshots, finite_enclosures:checkedCuts,ensemble_snapshots:ensembleSnapshots,
    maximum_poisson_residual:maxResidual, corrected_settings:Object.keys(collision).length,
    module_imports:WebAssembly.Module.imports(mod).length, patch_sha256:digest}, null,2));
