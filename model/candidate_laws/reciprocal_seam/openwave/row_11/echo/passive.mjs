// Usage: node passive.mjs path/to/tours.json path/to/large-defect-collider
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';

const [tour, collider] = process.argv.slice(2);
const sha = b => createHash('sha256').update(b).digest('hex');
const input = readFileSync(tour);
const t = JSON.parse(input);
assert.equal(sha(input), '3d1bae4a3eca3ca3f2daca4d1f2d944e58bc2b5a3fd79dcfc66c4f71e1e13ba2');
const root = resolve(collider, 'docs/LSS');
const wasm = readFileSync(resolve(root, 'engine/lss.wasm'));
const reader = resolve(root, 'electric-field.js');
assert.equal(sha(wasm), t.kernel_sha256);
assert.equal(sha(readFileSync(reader)), t.reader_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, rational, showFraction, materialTerms} = await import(pathToFileURL(reader));
const sites = t.owners.map(BigInt);
const edges = t.links.map(([a,b]) => [sites[a], sites[b]]);
const faces = [t.A,t.B].map(f => f.owners.map(BigInt));
const charge = s => kernel.electric_charge_thirds(s);
const checks = t.checks.charged;
const out = [];
for (const stage of ['source','receiver']) {
  const start = stage === 'source' ? 0 : 1;
  const cycle = start ? t.words.receiver_cycle : t.words.cycle;
  // The receipt's delivery follows a forward cycle.
  const records = checks.map((c,j) => start ? checks[(j+2)%3].after_cycle_and_delivery : c.base);
  for (const [j, record] of records.entries()) {
    const field = new ElectricField(edges,faces,edges.map(([a,b],k) => [a,b,rational(record.field[k])]));
    const stocks = new Map(sites.map((o,i) => [o,record.stocks[i]]));
    const holder = sites[start+2*j];
    assert.equal(stocks.get(holder), 5);
    for (const [a,b] of edges) {
      const u = stocks.get(a), v = stocks.get(b);
      const terms = materialTerms(kernel,'repair',u,v);
      assert.equal(terms.length,1);
      const h = terms[0];
      assert.deepEqual([h.left,h.right,h.changeThirds,h.amplitudeHalves],[u,v,0,2]);
    }
    function locate() {
      const q = sites.map(o => {
        const value = field.enclosed([o]);
        assert.deepEqual(value, rational(charge(stocks.get(o))));
        return Number(value.n);
      });
      const hit = q.slice(0,6).flatMap((v,i) => v===-3 ? [Number(sites[i])] : []);
      assert.equal(hit.length,1);
      return hit[0];
    }
    function checkRecord(expected) {
      assert.deepEqual([...stocks.values()],expected.stocks);
      for (const [k,[a,b]] of edges.entries()) assert.deepEqual(field.read(a,b),rational(expected.field[k]));
      for (const f of field.faces.values()) assert.deepEqual(f.magnetic,rational(0));
    }
    const recordsHeld = [];
    for (let n=0; n<=3; n++) {
      if (n) field.step();
      assert.equal(locate(), Number(holder));
      const [a,b] = edges[0];
      const shared = field.read(a,b);
      assert.deepEqual(field.read(b,a),rational(-shared.n,shared.d));
      recordsHeld.push([locate(),showFraction(shared)]);
    }
    for (let n=0; n<3; n++) field.step(rational(1,3),true);
    checkRecord(record);
    for (const [a,b] of cycle) {
      const {term} = field.compare(kernel,'exchange',stocks,sites[a],sites[b],0);
      assert.equal(term.amplitudeHalves,2);
    }
    checkRecord(records[(j+1)%3]);
    assert.equal(locate(), Number(sites[start+2*((j+1)%3)]));
    out.push({stage,holder:Number(holder),passive_holder_and_shared_flux:recordsHeld,
              booked_cycle_holder:locate()});
  }
}

// Amplitudes below are calculated on the coherent copies. No field phase
// is inferred from the sharp flux readings in the replay above.
const index = [0,1,2];
const C = (r,i=0) => [r,i];
const add = ([x,y],[u,v]) => C(x+u,y+v);
const mul = ([x,y],[u,v]) => C(x*u-y*v,x*v+y*u);
const conj = ([x,y]) => C(x,-y);
const neg = ([x,y]) => C(-x,-y);
const sum = a => a.reduce(add,C(0));
const norm2 = ([x,y]) => x*x+y*y;
const third = a => mul(C(1/3),a);
const omega = n => [C(1),C(-1/2,Math.sqrt(3)/2),C(-1/2,-Math.sqrt(3)/2)][(n%3+3)%3];
const matrix = f => index.map(i => index.map(j => f(i,j)));
const mean = f => index.reduce((s,i) => s+f(i),0)/3;
const near = (x,y) => assert.ok(Math.abs(x-y)<1e-12);
const round = x => Number(x.toFixed(12));
function compare(name,W,wantP,wantBound) {
  const p = mean(j => norm2(W[(j+1)%3][j])+norm2(W[(j+2)%3][j]));
  const a = index.map(k => third(sum(index.flatMap(i =>
    index.map(j => mul(W[i][j],omega(k*(i-j))))))));
  const bound = mean(i => norm2(add(a[i],neg(a[(i+1)%3]))))/3;
  const x = d => norm2(third(sum(index.map(j => W[(j+d)%3][j]))));
  near(x(1)+x(2),bound);
  near(p,wantP);
  near(bound,wantBound);
  for (const i of index) for (const j of index) {
    const g = sum(index.map(k => mul(conj(W[k][i]),W[k][j])));
    near(g[0],Number(i===j));
    near(g[1],0);
  }
  return {name,matched_return:a.map(z => z.map(round)),transfer:round(p),bound:round(bound)};
}
const controls = [
  compare('booked_cycle',matrix((i,j) => C(Number(i===(j+1)%3))),1,1),
  compare('site_sign',matrix((i,j) => C(i===j ? (i===0 ? -1 : 1) : 0)),0,0),
  compare('swap_two_sites',matrix((i,j) => C(Number(i===[1,0,2][j]))),2/3,2/9)
];
// Reversible tag comparison, then a supplied phase on each tag, then undo.
for (const [name,z] of [['half_turn',[C(1),C(-1),C(1)]],
                       ['half_turn_complex',[C(1),C(-1),C(0,1)]]]) {
  const W = matrix((i,j) => third(sum(index.map(k => mul(z[k],omega(k*(j-i)))))));
  controls.push(compare(name,W,8/9,8/9));
}

console.log(JSON.stringify({release:t.release,run:t.run,manifest_sha256:t.manifest_sha256,
  tours_sha256:sha(input),kernel_sha256:t.kernel_sha256,reader_sha256:t.reader_sha256,
  faces:[t.A.id,t.B.id],record_counts:[0,1,2,3],shared_link:t.owners.slice(0,2),
  ordinary_columns:edges.length*out.length,passive:out,coherent_controls:controls},null,2));
