// From the RER checkout: node model/candidate_laws/reciprocal_seam/openwave/row_12/verify_observer_paths.mjs ../large-defect-collider
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve,join} from 'node:path';
import {pathToFileURL} from 'node:url';

const here = n => readFileSync(new URL(n,import.meta.url));
const load = n => JSON.parse(here(n));
const sha = b => createHash('sha256').update(b).digest('hex');
const base = resolve(process.argv[2] ?? '../large-defect-collider','docs/LSS');
const host=JSON.parse(readFileSync(join(base,'data/excitations/level202-r7904-field-response-panel.json')));
const reader=join(base,'electric-field.js');
assert.equal(sha(readFileSync(reader)),host.field_reader_sha256);
const {ElectricField,rational,showFraction}=await import(pathToFileURL(reader));
const frac=s=>{const [n,d='1']=String(s).split('/');return rational(BigInt(n),BigInt(d));};
const turn=q=>rational(q.n,3n*q.d);
const less=(a,b)=>a.n*b.d < b.n*a.d;
const gap=q=>{
  const x=(q.n%q.d+q.d)%q.d, y=q.d-x;
  return rational(x<y ? x : y,q.d);
};
const frozen=load('blind-winding-field.json'), forecast=load('blind-winding-prediction.json');
const cert=load('observer-path-certificates.json');

function checkRoute(field, path, start, finish, directAllowed){
  const rows=path.rows;
  assert.equal(rows[0],start);
  assert.equal(rows.at(-1),finish);
  assert.equal(new Set(rows).size,rows.length);
  assert.equal(path.outward_turns.length,rows.length-1);
  assert.equal(path.peer_turns.length,rows.length-1);
  let min=null;
  for(let j=1;j<rows.length;j++){
    const u=rows[j-1],v=rows[j];
    if(!directAllowed) assert.ok(!(u===start && v===finish));
    const left=turn(field.read(u,v)), right=turn(field.read(v,u));
    assert.equal(showFraction(left),path.outward_turns[j-1]);
    assert.equal(showFraction(right),path.peer_turns[j-1]);
    assert.equal(left.n*right.d,-right.n*left.d);
    const ab=gap(left); assert.ok(ab.n>0n);
    if(min===null || less(ab,min)) min=ab;
  }
  assert.equal(showFraction(min),path.margin_turns);
}

// Flood by repeated whole-frontier relaxations; no shortest-path predecessor tree is used.
function canReach(field, edges, from, target, allow) {
  const reached=new Set([from]);
  let old;
  do {
    old=reached.size;
    for(const [u,v] of edges){
      if(reached.has(u) && allow(u,v,turn(field.read(u,v)))) reached.add(v);
      if(reached.has(v) && allow(v,u,turn(field.read(v,u)))) reached.add(u);
    }
  } while(old!==reached.size);
  return reached.has(target);
}

function verify(r){
  assert.equal(r.native_manifest_sha256,forecast.native_manifest_sha256);
  assert.equal(r.field_receipt_sha256,sha(here('blind-winding-field.json')));
  assert.equal(r.predicted_witnesses_sha256,sha(here('blind-winding-prediction.json')));
  for(const [k,c] of Object.entries(r.cases)){
    const w=forecast.witnesses[k], a=w.source_row,b=w.receiver_row;
    assert.equal(c.initiator.row,a); assert.equal(c.partner.row,b);
    const tag=w.predicted_turns_after_booking;
    assert.equal(c.initiator.turn,tag.source);
    assert.equal(c.partner.turn,tag.receiver);
    for(const [i,apt] of c.apertures.entries()){
      const old=frozen.cases[k].apertures[i], faces=w.face_apertures[i], edges=old.edges;
      assert.equal(apt.faces,faces.length);
      assert.deepEqual(apt.gateways_row_slot_peer_reverse.map(([u,s,v,t])=>[u,v]),edges);
      const sides=new Set(edges.flat());
      const initial=values=>edges.map(([u,v],j)=>[u,v,frac(values[j])]);
      const make=values=>new ElectricField(edges,faces,initial(values));
      const circumference=faces[0];
      const pulse=edges.map(([u,v])=>{
        const i=circumference.indexOf(u), j=circumference.indexOf(v);
        if(i<0 || j<0) return 0;
        if((i+1)%circumference.length===j) return 1;
        if((j+1)%circumference.length===i) return -1;
        return 0;
      });
      for(const [j,s] of apt.settings.entries()){
        const oldSetting=old.settings[j], h=frac(oldSetting.step), ticks=Number(h.d);
        assert.equal(s.step,oldSetting.step);assert.equal(s.snapshots.length,ticks+1);
        const f=make(old.opening_field_thirds), stat=make(old.same_charge_curl_free_thirds), loop=make(pulse);
        let nloops=0, ndress=0;
        for(const [n,snap] of s.snapshots.entries()){
          assert.equal(snap.tick,n); assert.equal(snap.time,showFraction(rational(BigInt(n),h.d)));
          const significant=(u,v,q)=>gap(q).n>0n;
          const phasePath=canReach(f,edges,a,b,significant);
          const dressPath=canReach(stat,edges,a,b,significant);
          const loopPath=canReach(loop,edges,a,b,significant);
          const active=gap(turn(f.enclosed([a]))).n>0n;
          for (const u of sides) {
            const expected=u===a ? tag.source : u===b ? tag.receiver : '0';
            assert.equal(showFraction(turn(f.enclosed([u]))),expected);
            assert.equal(showFraction(turn(stat.enclosed([u]))),expected);
            assert.equal(showFraction(turn(loop.enclosed([u]))),'0');
          }
          assert.equal(snap.endpoint_link,phasePath&&active);
          assert.equal(snap.direct_turn,showFraction(turn(f.read(a,b))));
          assert.equal(snap.phase_active_seams,edges.reduce((acc,[u,v])=>acc+Number(significant(u,v,turn(f.read(u,v)))),0));
          if(phasePath){
            checkRoute(f,snap.widest_path,a,b,true);
            const m=frac(snap.widest_path.margin_turns);
            assert.equal(canReach(f,edges,a,b,(u,v,q)=>less(m,gap(q))),false);
            const allowed=(u,v,q)=>!(u===a&&v===b) && significant(u,v,q);
            assert.equal(Boolean(snap.bypass_path),canReach(f,edges,a,b,allowed));
            if(snap.bypass_path) checkRoute(f,snap.bypass_path,a,b,false);
            const pos=snap.positive_lift_rows;
            assert.equal(Boolean(pos),canReach(f,edges,a,b,(u,v,q)=>q.n>0n&&significant(u,v,q)));
            if(pos) {
              assert.equal(pos[0],a); assert.equal(pos.at(-1),b);
              for(let j=1;j<pos.length;j++){
                const q=turn(f.read(pos[j-1],pos[j]));
                assert.ok(q.n>0n&&gap(q).n>0n);
              }
            }
          }
          ndress+=Number(dressPath&&active); nloops+=Number(loopPath);
          if(!n) {
            assert.equal(Boolean(s.checks.dressing_path),dressPath);
            assert.equal(Boolean(s.checks.initial_neutral_loop_path),loopPath);
            if(dressPath)checkRoute(stat,s.checks.dressing_path,a,b,true);
            if(loopPath)checkRoute(loop,s.checks.initial_neutral_loop_path,a,b,true);
          }
          if(n<ticks)for(const field of [f,stat,loop])field.step(h);
        }
        assert.equal(s.checks.circulation_path,nloops);
        assert.equal(s.checks.circulation_charged_path,0);assert.equal(s.checks.dressing_linked,ndress);
        assert.deepEqual(edges.map(([u,v])=>showFraction(f.read(u,v))),oldSetting.all_seams_thirds);
      }
    }
  }
}
verify(cert);
const baseSnap=x=>x.cases.fractional.apertures[0].settings[0].snapshots;
for(const damage of [
 x=>{baseSnap(x)[0].widest_path.peer_turns[0]='1/3';},
 x=>{baseSnap(x)[1].bypass_path=baseSnap(x)[1].widest_path;},
 x=>{baseSnap(x)[2].time=baseSnap(x)[1].time;},
 x=>{x.cases.zero.apertures[0].settings[0].snapshots[0].endpoint_link=true;},
 x=>{x.cases.fractional.apertures[0].settings[0].checks.circulation_charged_path=1;}
]){
  const bad=structuredClone(cert);damage(bad);assert.throws(()=>verify(bad));
}
// An integral lifted reading is nonzero but has exactly the trivial character in either orientation.
for (const s of ['1','-1','0','2']) assert.equal(gap(frac(s)).n,0n);
console.log('Independent Calibrated LDC reader verified each path, signed receipt pair, modulo-one support, alternative and meter margin. Five corrupted records rejected.');
