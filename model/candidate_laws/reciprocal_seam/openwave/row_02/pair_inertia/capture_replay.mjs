/** Reopen the collider's booked ports and every issued work-receiver trial. */
import {createHash} from 'node:crypto';
import {readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const [checkout, flag] = process.argv.slice(2);
if (!checkout || process.argv.length > 4 || (flag && flag !== '--write')) {
  throw Error('Usage: node capture_replay.mjs COLLIDER_CHECKOUT [--write]');
}
const pins = {
  'capture-lab.js': '8667c87e62f7ac42825a91e1888ff8769ff4f6e9b459ab85dc15d7d1e0ffdb3b',
  'engine/exchange.wasm': '5f8f8c1d1b2c2270445c042c6b9a33fceb6eca9a448b595edb7bdf54fa37db36',
  'data/capture-receipts.bin': '1a6060ae410679ccde28251706ed6f758b112f688ddd58b13ed0d07a78ccbcca',
  'data/capture-kernel.json': '120b83ef8c88b246cb47d4bbd8f8d7226d7809897f34d9be117e8bbdbf27b4f9',
  'data/exchange-rings.json': '2e38b1ff708afd04f7e8e96504bcf3a132dad77c4d1122f626b57c0c72f745b0',
  'data/colour-routes.json': '27e0be495d0a889398fd740d5c5cf228dbf723b18070ceda8d9701b7f765b0e4',
  'data/probe-fixtures.json': 'e04696a58d9e4d76e4cfad4e08be1ae159ead098a23c5f73a903ebd66ed0e2d7',
  'data/guide-rings.json': '6bfb18223c2e0fc414246ea7e13470a0312b595ebe10cb1bd256a6291c034e9d',
  'data/material-ports.json': '8b5d5f4de59faa63cf13df56eb504d4cfe29d5d4247fe4679a9bc9e7a65aaaca',
};
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
function require(ok, message) { if (!ok) throw Error(message); }
async function load(path) {
  const raw = await readFile(join(checkout, 'docs', 'LSS', path));
  const bytes = /\.(json|js)$/.test(path) ? Buffer.from(raw.toString('utf8').replaceAll('\r\n', '\n')) : raw;
  require(sha(bytes) === pins[path], 'Different collider input: ' + path);
  return path.endsWith('.json') ? JSON.parse(bytes) : bytes;
}
const [source, wasm, journal, kernel, rings, long, fixtures, guides, ports] =
  await Promise.all(Object.keys(pins).map(load));
require(long.source_sha256 === pins['data/exchange-rings.json'] &&
        kernel.native_survey_sha256 === long.source_sha256, 'Capture and longer rings have different ancestry');
const same = (a,b) => JSON.stringify(a) === JSON.stringify(b);
function mouths(board, station) {
  const charter = ports.boards[board], spans = charter.coverage_gap_length_pairs;
  let end = 0, covered = false;
  for (let i=0; i<spans.length; i+=2) {
    const start = end + spans[i]; end = start + spans[i+1];
    if (station >= start && station < end) { covered=true; break; }
  }
  require(covered && Number.isSafeInteger(station), 'Uncovered station');
  let frame = charter.root_frame;
  for (let k=charter.chart_depth-1; k>=0; --k) {
    frame = ports.child_frames[frame][Number((BigInt(station) >> BigInt(2*k)) & 3n)];
  }
  return ports.material_ports_by_slot[frame];
}
const gateways = {}, routes = [];
for (const ring of rings.rings) {
  const fixture = fixtures.cases.find(f => f.board===ring.board && f.id===ring.id);
  const guide = guides.find(g => g.board===ring.board && g.id===ring.id);
  require(fixture.shard_sha256===guide.archive_shard_sha256 && guide.archive_shard_sha256===ring.survey_sha256,
          'Archive shard changed');
  const links = guide.ring_indices.map((idx,j) => {
    const other=guide.ring_indices[(j+1)%6], [out,back]=guide.facing_slots[j];
    require(fixture.ports.some(v=>same(v,[idx,out,other,back])||same(v,[other,back,idx,out])),
            'Unbooked reciprocal link');
    return [fixture.nodes[idx],out,fixture.nodes[other],back];
  });
  gateways[ring.id]=links;
  for (const n of [18,24,30]) {
    const row=long.routes.find(v=>v.fixture===ring.id && v.board===ring.board && v.length===n);
    require(row.sites.length===n && (n!==18||same(row.sites,ring.sites)), 'Different capture route');
    const sites=row.sites.map(({station,port,slot})=>{
      const location=mouths(ring.board,station).indexOf(port);
      require(slot===(location<0?null:location), 'Material mouth differs from its address chart');
      return [station,port,slot];
    });
    const external=[];
    for (let j=0;j<n;++j) {
      const [a,,s]=sites[j], [b,,t]=sites[(j+1)%n];
      if (a!==b) external.push([a,s,b,t]);
    }
    require(same(links,external), 'Route does not cross the measured slots');
    routes.push({board:ring.board,fixture:ring.id,length:n,sites});
  }
}
const {captureTrial,captureMenu}=await import('data:text/javascript;base64,'+source.toString('base64'));
const api=(await WebAssembly.instantiate(wasm)).instance.exports;
const menu=captureMenu(rings), byId=new Map(rings.rings.map(r=>[r.id,r]));
require(menu.length===3240 && journal.length===32*menu.length, 'Incomplete acquisition');
const columns=['primary_adjacent_before','primary_adjacent_after','before_bound','before_reactive',
  'bound_return','reactive_return','storage_high','secondary_receiver_high',
  'low_outside_bound','low_bound','high_outside_bound','high_bound','initial_seam_sum','final_seam_sum'];
const sums=Buffer.alloc(2*columns.length*menu.length);
const menus=createHash('sha256');
for (const [j,c] of menu.entries()) {
  const t=captureTrial(c,byId.get(c.fixture),kernel,api), r=t.reading;
  require(sha(JSON.stringify(r)) === journal.subarray(32*j,32*j+32).toString('hex'), 'Different reading: '+c.id);
  const total=a=>a.reduce((x,y)=>x+y,0);
  const counts=[...columns.slice(0,8).map(k=>r[k]),...r.joint_storage_bound,total(t.initialEnergy),total(t.finalEnergy)];
  require(c.shots===8192 && counts.every(x=>Number.isInteger(x)&&x>=0&&x<=65535) &&
          total(r.joint_storage_bound)===c.shots, 'Invalid integer counts');
  counts.forEach((v,k)=>sums.writeUInt16LE(v,2*(j*columns.length+k)));
  menus.update(c.id+'\n');
}
// The return amplitude is measured against the matching initial adjacent word.
// The same length-24 exchange runs on each longer fixture circuit.
const finiteQ=[];
for (const mode of [12,6]) {
  require(api.exchange_init(24,2,24),'Failed to prepare the longer ring');
  for (let k=0;k<24;++k) require(api.exchange_edge(k,(k+1)%24),'Unbooked ring edge');
  require(api.exchange_launch(0,mode,1,0),'Failed adjacent two-stock preparation');
  for (let k=0;k<4;++k) require(api.exchange_step(.25),'Failed finite-q evolution');
  finiteQ.push({length:24, mode, time:1, return_amplitude:[0,1].map(component=>api.exchange_return(component))});
}
const out={revision:'a08d3f44a9f9a5b7c048dfb73780d8423566e2f6',inputs:pins,
  fixture_gateways:gateways,routes,menu_sha256:menus.digest('hex'),count_columns:columns,
  shots:8192,settings:menu.length,finite_q_native:finiteQ,counts_u16le_base64:sums.toString('base64')};
const text=JSON.stringify(out)+'\n', target=new URL('./capture-observations.json',import.meta.url);
if (flag==='--write') await writeFile(target,text);
else require((await readFile(target,'utf8')).replaceAll('\r\n','\n')===text,'Different OPH capture deposit');
console.log('Verified 18 material circuits and 3,240 complete collider work readings');
