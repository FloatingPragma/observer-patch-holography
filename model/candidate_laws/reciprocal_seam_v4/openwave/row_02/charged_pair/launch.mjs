// Reconstruct both unfiltered launches from Collider columns and replay their readings.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {replay, returnTest} from './formation.mjs';

assert.ok(process.argv[2], 'node launch.mjs PATH_TO_LDC');
const local = name => resolve(process.argv[2], 'docs/LSS', name);
const {enrolledSphere} = await import(pathToFileURL(local('native-preparation.js')));
const doc = JSON.parse(readFileSync(new URL('weigh.json', import.meta.url)));
const observed = JSON.parse(readFileSync(new URL('launch.json', import.meta.url)));
const emitted = JSON.parse(readFileSync(new URL('emission.json', import.meta.url)));
const signs = JSON.parse(readFileSync(new URL('exchange.json', import.meta.url)));
const bytes = readFileSync(local('engine/lss.wasm'));
assert.equal(createHash('sha256').update(bytes).digest('hex'),
  '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance:{exports:k}} = await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(), 1);
const {owners, wiring, seed} = enrolledSphere({level:doc.level, seed:doc.seed});
assert.equal(owners, 5120);
assert.equal(seed, String(doc.seed));
const short = JSON.parse(readFileSync(new URL('opening.json', import.meta.url)));
const waves = JSON.parse(readFileSync(new URL('../../row_30/waves.json', import.meta.url)));
for (const key of ['level','seed','manifest_sha256','archive_sha256']) {
  assert.equal(short[key], doc[key]);
  assert.equal(emitted[key], doc[key]);
  assert.equal(signs[key], doc[key]);
  assert.equal(short[key], waves[key]);
}
assert.deepEqual(short.holders, waves.holders);
assert.deepEqual(short.priorities, waves.ranks);
const linked = (i,j) => wiring.peers.slice(3*i, 3*i+3).includes(j);
const column = (op,x,y,i=0) => Array.from({length:6}, (_,j)=>k.electric_term_value(op,x,y,i,j));
for (const x of [0,4,5]) for (const y of [0,4,5]) {
  assert.equal(k.electric_term_count(1,x,y), 1);
  assert.deepEqual(column(1,x,y), [y,x,2,-1,0,k.electric_charge_thirds(y)-k.electric_charge_thirds(x)]);
}
const formed = JSON.parse(readFileSync(new URL('formation.json', import.meta.url)));
for (const key of ['level','seed','manifest_sha256','archive_sha256']) assert.equal(formed[key],doc[key]);
replay(formed, linked, column, x=>k.electric_charge_thirds(x), owners);
console.log('Charge formation, both wait controls and delayed joint rates verified');
const fork = JSON.parse(readFileSync(new URL('fork.json', import.meta.url)));
for (const key of ['level','seed','manifest_sha256','archive_sha256']) assert.equal(fork[key],doc[key]);
returnTest(fork,formed,column);
console.log('Eleven return routes and five exchange comparisons verified');
const delta = column(1,5,0)[5];
assert.equal(delta, 3);
function schedule(chart) {
  const layers = [], ready = Array(chart.holders.length).fill(0);
  const order = chart.priorities.map((_,j)=>j).sort((i,j)=>chart.priorities[i]-chart.priorities[j]);
  for (const j of order) {
    const t = Math.max(ready[j],ready[j+1]);
    (layers[t] ??= []).push(j);
    ready[j] = ready[j+1] = t+1;
  }
  return layers;
}
const charge = x => k.electric_charge_thirds(x);
function flight(panel, bank, chart, source, g = Math.PI/4) {
  const path = chart.holders, n = path.length, a = path.indexOf(source.source[0]);
  assert.equal(path[a+1], source.source[1]);
  const layers = schedule(chart);
  assert.equal(layers.length, source.counts_per_sweep);
  if (chart === doc) assert.deepEqual(layers, doc.layers);
  const f = panel.field, balance = new Int32Array(owners), price = [0];
  assert.equal(bank.field, f);
  function put(i,j,e) {
    assert.ok(linked(i,j) && linked(j,i));
    balance[i] += e;
    balance[j] -= e;
  }
  if (chart === short) {
    // The fixed exterior routing is linear in f. Combine the two Row 30
    // solutions, then verify every outward sum, including the added settings.
    for (const r of waves.charged) for (const [i,j,e] of r.external) {
      put(i,j,e*(r.f === 0 ? 1+f : -f));
    }
    for (const j of [1,2,3]) balance[j] -= charge(j);
  } else {
    for (const link of panel.fixed) put(...link);
    for (const [j,x] of panel.held) balance[j] -= charge(x);
  }
  balance[path[0]] -= charge(5);
  for (let j=0; j<n-1; j++) {
    const middle = j%2 ? -3-f : f;
    const e = chart === short ? middle : j<72 ? -3 : j>=128 ? 0 : middle;
    put(path[j],path[j+1],e);
    price.push(price[j]+((e+delta)**2-e**2)/108);
  }
  assert.ok(balance.every(x=>x===0));
  const re = new Float64Array(n*n), im = new Float64Array(n*n);
  assert.equal(k.electric_term_count(0,0,6),4);
  for (let i=0; i<4; i++) {
    const [x,y,sign,coin,contrast,write] = column(0,0,6,i);
    assert.deepEqual([x,y].sort(),[4,5]);
    assert.equal(contrast,-2);
    assert.equal(write,charge(x));
    assert.equal(sign,x===4 ? 1 : -1);
    // Both collars produce the same normalized release.
    if (!coin) re[x===5 ? a*n+a+1 : (a+1)*n+a] = sign/Math.SQRT2;
  }
  const recorded = source === emitted;
  const x0 = recorded ? path.indexOf(bank.lower) : a;
  const y0 = 2*a+1-x0;
  if (recorded) {
    assert.ok(x0 === a || x0 === a+1);
    assert.ok(Math.abs(re[x0*n+y0]**2-.5) < 1e-14);
    re.fill(0);
    re[x0*n+y0] = 1;
  }
  // Prepay the entire electric price. Each live swap replaces the two
  // incident prepaid phases by the joint two-word exponential.
  function visit(j) {
    function orbit(u,v,d) {
      const w = Math.hypot(g,d), b = Math.sin(w)/w, c = Math.cos(w);
      const x = re[u], y = im[u], z = re[v], h = im[v];
      const p = Math.cos(g+d), q = Math.sin(g+d);
      const r = Math.cos(g-d), s = Math.sin(g-d);
      const l = p*x+q*y, m = p*y-q*x, t = r*z+s*h, o = r*h-s*z;
      re[u] = c*l-b*(d*m+g*o);
      im[u] = c*m+b*(d*l+g*t);
      re[v] = c*t+b*(d*o-g*m);
      im[v] = c*o+b*(g*l-d*t);
    }
    const half = (price[j+1]-price[j])/2;
    orbit(j*n+j+1,(j+1)*n+j,half);
    for (let i=0; i<n; i++) if (i!==j && i!==j+1) {
      orbit(j*n+i,(j+1)*n+i,half);
      orbit(i*n+j,i*n+j+1,0);
    }
  }
  const prob = (x,y) => re[x*n+y]**2+im[x*n+y]**2;
  const close = (u,v) => assert.ok(Math.abs(u-v)<2e-11, [u,v].join(' vs '));
  function even(theta) {
    let u = 0, v = 0;
    for (let x=0; x<n; x++) {
      const arg = theta*Math.floor(x/2), c = Math.cos(arg), s = Math.sin(arg);
      for (let i=x*n; i<(x+1)*n; i++) {
        u += c*re[i]+s*im[i];
        v += c*im[i]-s*re[i];
      }
    }
    return (u*u+v*v)/(n*(n-1));
  }
  const at = x => Array.from({length:n}, (_,y)=>prob(x,y)).reduce((u,v)=>u+v,0);
  const last = recorded ? 60 : chart === short ? 4 : 100;
  for (let t=0; t<=last; t++) {
    if (bank.exchange && signs.counts.includes(t)) {
      let overlap = 0;
      for (let x=0; x<n; x++) for (let y=0; y<n; y++) {
        const i = x*n+y, j = y*n+x;
        overlap += re[i]*re[j]+im[i]*im[j];
      }
      close((1-overlap)/2,bank.exchange[signs.counts.indexOf(t)]);
    }
    if (chart === short) {
      if (t===1) close(at(a+1),bank.rates.right);
      if (t===2) close(at(a-1)+at(a+2),bank.rates.out);
      if (t===2 || t===4) {
        close(even(Math.PI),bank.rates['rest'+t/2]);
        close(even(1.5*Math.PI),bank.rates['turn'+t/2]);
      }
    } else if (recorded) {
      if (bank.original_pair && t%5===0) close(prob(x0,y0),bank.original_pair[t/5]);
    } else if (t && t%5===0) close(prob(a,a+1)+prob(a+1,a),bank.both_occupied[t/5-1]);
    const stop = !recorded && panel.unfiltered?.find(r=>r.count===t);
    if (stop) {
      let total = 0, near = 0;
      for (let x=0; x<n; x++) for (let y=0; y<n; y++) {
        const p = prob(x,y);
        total += p;
        if (Math.abs(x-y)<=7) near += p;
      }
      close(total,1);
      close(near,stop.close);
    }
    if (t===last) break;
    for (let x=0; x<n; x++) {
      const c = Math.cos(price[x]), s = Math.sin(price[x]);
      for (let i=x*n; i<(x+1)*n; i++) {
        const r = re[i], z = im[i];
        re[i] = c*r+s*z;
        im[i] = c*z-s*r;
      }
    }
    for (const j of layers[t%layers.length]) visit(j);
  }
}
assert.equal(doc.backgrounds.length,2);
assert.equal(observed.panels.length,2);
doc.backgrounds.forEach((p,i)=>flight(p,observed.panels[i],doc,observed));
assert.equal(short.panels.length,4);
short.panels.forEach(p=>flight(p,p,short,short));
assert.deepEqual(emitted.source, observed.source);
assert.equal(emitted.panels.length,2);
assert.deepEqual(signs.source, emitted.source);
assert.deepEqual(signs.counts, [0,5,60]);
emitted.panels.forEach(({field,marked},i)=>{
  assert.deepEqual(marked.map(b=>b.lower),emitted.source);
  for (const bank of marked) {
    assert.equal(bank.original_pair.length,13);
    const panel = signs.panels[i];
    assert.equal(panel.field,field);
    const sign = panel.marked.find(r=>r.lower===bank.lower);
    assert.equal(sign.registered.length,3);
    assert.equal(sign.half_rate.length,3);
    flight(doc.backgrounds[i],{field,...bank,exchange:sign.registered},doc,emitted);
    flight(doc.backgrounds[i],{field,lower:bank.lower,exchange:sign.half_rate},doc,emitted,Math.PI/8);
  }
});
console.log('Collider wiring, electric columns, 40 returns, 14 separations, 24 opening rates, 52 recorded returns and 24 exchange signs verified');
