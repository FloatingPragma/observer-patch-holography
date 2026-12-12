// Exact rational checks using the unmodified Collider field.
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
const {SphereField} = await import(pathToFileURL(process.argv[2]));
const tests = JSON.parse(readFileSync(0, 'utf8'));
const frac = (n,d=1n) => ({n:BigInt(n),d:BigInt(d)});
const show = ({n,d}) => n.toString()+'/'+d.toString();
const records = tests.map(({patch, drive, X, lam, N, shot, sharp}) => {
  const {left, right, corners, e, taps} = patch;
  const chart = {left, right, corners, faces:corners.length};
  const load = (values) => new SphereField(chart).load(values);
  const ind = drive.map(v => v/3);
  const full = load(e.map(v => frac(v)));
  const mode = load(ind.map(v => frac(v*X,lam*N)));
  const residual = load(e.map((v,i) => frac(v*lam*N-ind[i]*X,lam*N)));
  const narrow = load(e.map(v => frac(v)));
  const replay = load(sharp.map(v => frac(v))).step();
  const s = drive.findIndex((x,i)=> x && e[i]);
  narrow.kickSeam(s,frac(-e[s]));
  const support = new Set();
  drive.forEach((v,i)=>{ if(v){support.add(taps[i][0]);support.add(taps[i][3]);} });
  let witness;
  const lines = [];
  for(let n=0; n<=8; n++){
    const work = [1,-1].map(d=>{
      const f = full.clone();
      drive.forEach((v,i)=>{if(v)f.kickSeam(i,frac(v*d));});
      return show(f.form());
    });
    const y = full.flux(0), z = full.flux(1);
    const exterior = [];
    for(let i=0;i<e.length;i++){
      if(drive[i])continue;
      assert.equal(mode.E[i],0n);
      assert.equal(full.E[i]*residual.den,residual.E[i]*full.den);
      if(support.has(taps[i][0])||support.has(taps[i][3]))continue;
      exterior.push(i);
      if(n===1 && left[i]>1 && !witness && full.E[i]*narrow.den!==narrow.E[i]*full.den){
        assert(taps[i].slice(6).every(x=>!x) && right[i]>=0);
        const sides = [left[i],right[i]];
        const dependencies = e.map((_,k)=>k).filter(k=>sides.includes(left[k])||sides.includes(right[k]));
        assert.deepEqual(dependencies.filter(k=>sharp[k]!==e[k]),[s]);
        assert.equal(sharp[s],0);
        assert.equal(narrow.E[i]*replay.den,replay.E[i]*narrow.den);
        witness={tap:taps[i].slice(0,6), original:show(full.seam(i)),
                 shot, dependencies:dependencies.length, replay:show(replay.seam(i)),
                 omit_projected:show(residual.seam(i)), omit_single:show(narrow.seam(i))};
      }
    }
    assert(exterior.length>0);
    assert(mode.b.slice(2).every(x=>x===0n));
    lines.push({n, reference:show(full.form()), mode:show(mode.form()), residual:show(residual.form()),
                work, phase_reading:show(frac(y.n*z.d-z.n*y.d,y.d*z.d)), outside:exterior.length});
    for(const f of [full,mode,residual,narrow])f.step();
  }
  assert(witness);
  return {witness,lines};
});
console.log(JSON.stringify(records));
