// 2a. Verify the simulated charge reports of holder 1950 from Collider columns.
// Run node gap.mjs PATH_TO_LDC. No Python matrices or fitted frequencies enter flight.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {add, mul, phase, prob, turn} from './formation.mjs';

assert.ok(process.argv[2], 'node gap.mjs PATH_TO_LDC');
const local = file => resolve(process.argv[2], 'docs/LSS', file);
const {nativeRegion, settle} = await import(pathToFileURL(local('native-settlement.js')));
const digest = data => createHash('sha256').update(data).digest('hex');
const bytes = readFileSync(local('engine/lss.wasm'));
assert.equal(digest(bytes), '2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916');
const {instance:{exports:k}} = await WebAssembly.instantiate(bytes);
assert.equal(k.electric_abi_version(), 1);
const charge = x => k.electric_charge_thirds(x);
const column = (op,x,y,i=0) => Array.from({length:6}, (_,j)=>k.electric_term_value(op,x,y,i,j));

const text = readFileSync(new URL('gap.json', import.meta.url),'utf8').replaceAll('\r\n','\n');
const data = JSON.parse(text);
const motion = JSON.parse(readFileSync(new URL('gap_motion.json', import.meta.url)));
assert.equal(motion.gap_sha256,digest(text));
assert.equal(data.release, '20261203-electric-seams-v1');
assert.equal(data.manifest_sha256, 'c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6');
assert.equal(data.archive_sha256, 'bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593');
const archive = new URL('../../../../reciprocal_seam/runs/level4-seed2026120113.npz', import.meta.url);
assert.equal(digest(readFileSync(archive)),data.archive_sha256);
assert.deepEqual([data.level,data.seed,data.delay_sums,data.lag,data.equal_price],
  [4,2026120113,6,512,.0002]);
assert.equal(data.resolution,1e-9);
assert.deepEqual([0,1,2,3,4,5,6].map(charge),[0,1,1,1,0,-3,-3]);
const path = [2004,2036,2024,1940,1943,1941,1949,1951,1950,1938,4129,4131,4130,4142,4137,4139];
const donor = 1948, middle = 7, packed = 255, g = Math.PI/4;
assert.deepEqual(data.holders,path);
const sphere = nativeRegion({level:4,seed:2026120113});
const {ranks} = settle(sphere);
const peers = Array.from({length:sphere.owners},()=>new Map());
for (const [j,r] of ranks.entries()) if (r) peers[Math.floor(j/3)].set(sphere.peers[j],r);
assert.equal(peers.length,5120);
for (const [i,row] of peers.entries()) for (const [j,r] of row) assert.equal(peers[j].get(i),r);
assert.equal(peers[path[middle]].get(donor),21);
assert.deepEqual(path.slice(1).map((b,j)=>peers[path[j]].get(b)),data.priorities);
const routes = [];
for (let i=7;i>=1;i-=2) for (let j=8;j<=14;j+=2) routes.push([path[i],path[j]]);
assert.deepEqual(routes,data.routes);
for (let i=1;i<15;i+=2) if (i!==middle) {
  assert.ok(data.priorities[i]>Math.max(data.priorities[i-1],data.priorities[i+1]));
}

const near = (x,y) => assert.ok(Math.abs(x-y)<2e-10, x+' vs '+y);
let comparisons = 0, worst = 0;
function check(actual,receipt) {
  if (!Array.isArray(actual)) {
    assert.ok(Number.isFinite(receipt));
    near(actual,receipt);
    worst = Math.max(worst,Math.abs(actual-receipt));
    comparisons++;
    return;
  }
  assert.equal(actual.length,receipt.length);
  actual.forEach((v,i)=>check(v,receipt[i]));
}
const inside = (x,[lo,hi]) => assert.ok(lo<=x && x<=hi, x+' outside '+[lo,hi]);
// Low 16 bits place lowers. High 16 bits place neutral uppers.
const label = (word,j) => (word>>>j & 1)*5+(word>>>(16+j) & 1)*4;
const electricPrice = fields => fields.reduce((s,e)=>s+e*e,0)/108;

// Delete the guide edges. Route each local deficit separately to the root
// of the exterior breadth-first tree. Positive writes point from child to parent.
function prepare(base,strict,initial=packed) {
  const parent = new Map([[path[0],null]]), held = new Map();
  for (const [a] of parent) for (const b of [...peers[a].keys()].sort((x,y)=>x-y)) {
    const j = path.indexOf(a);
    if (parent.has(b) || (j>=0 && (path[j+1]===b || path[j-1]===b))) continue;
    parent.set(b,a);
    if (!path.includes(b) && held.size<24) held.set(b,1+held.size%3);
  }
  assert.equal(held.size,24);
  assert.ok(!held.has(donor));
  const demand = new Int32Array(peers.length);
  for (const [a,t] of held) demand[a] = charge(t);
  path.forEach((a,i)=>{ demand[a] = charge(label(initial,i))+(base[i-1]??0)-(base[i]??0); });
  const out = new Int32Array(peers.length);
  for (const [site,q] of demand.entries()) if (q) {
    assert.ok(parent.has(site));
    for (let a=site; a!==path[0]; a=parent.get(a)) out[a] += q;
  }
  const home = path[middle], balance = new Int32Array(peers.length);
  let target = 0;
  for (const [a,b] of parent) if (b!==null) {
    balance[a] += out[a];
    balance[b] -= out[a];
    if (a===home && b===donor) target += out[a];
    if (b===home && a===donor) target -= out[a];
  }
  assert.deepEqual(balance,demand);
  const incoming = target-charge(5), reports = [];
  assert.equal(target-incoming,charge(6));
  assert.equal(k.electric_term_count(0,0,6),4);
  for (let i=0; i<4; i++) {
    const [x,y,t,coin,contrast,write] = column(0,0,6,i);
    assert.deepEqual([x,y].sort(),[4,5]);
    assert.deepEqual([contrast,write],[-2,charge(x)]);
    reports.push([coin,x,incoming+write,t*t/4]);
    const [a,b,,,,delta] = column(1,x,y);
    const final = x===5 ? [x,y,incoming+write] : [a,b,incoming+write+delta];
    assert.deepEqual(final,[5,4,target]);
  }
  assert.deepEqual({incoming,reports,final:target},strict);
}

// A sparse map holds amplitudes of actual 16-bit charge placements. Applying
// the last contact can create a second transfer outside the flight sector.
function apparatus(base,initial=packed) {
  const cache = new Map();
  function word(bits) {
    if (!cache.has(bits)) {
      let q = 0;
      const fields = base.map((e,j)=>{
        q += charge(label(bits,j))-charge(label(initial,j));
        return e+q;
      });
      assert.equal(q+charge(label(bits,15))-charge(label(initial,15)),0);
      cache.set(bits,{fields,prepay:phase(-electricPrice(fields)),moves:[]});
    }
    return cache.get(bits);
  }
  function swap(bits,j) {
    const {fields,moves} = word(bits);
    if (!moves[j]) {
      const x = label(bits,j), y = label(bits,j+1);
      assert.equal(k.electric_term_count(1,x,y),1);
      const [a,b,t,,,delta] = column(1,x,y);
      assert.deepEqual([a,b,t],[y,x,2]);
      let dest = bits;
      if ((x===5)!==(y===5)) dest ^= 3<<j;
      if ((x===4)!==(y===4)) dest ^= 3<<(16+j);
      const after = fields.slice();
      after[j] += delta;
      assert.deepEqual(after,word(dest).fields);
      moves[j] = {dest,d:(after[j]**2-fields[j]**2)/108};
    }
    return moves[j];
  }
  // Pay every field once. Disjoint exchanges then change only their own link.
  function visit(v,edges,rate=g,equal=0) {
    let z = new Map();
    for (const [bits,a] of v) z.set(bits,mul(a,word(bits).prepay));
    for (const j of edges) {
      const out = new Map();
      const push = (bits,a) => out.set(bits,add(out.get(bits)??[0,0],a));
      for (const [bits,a] of z) {
        const {dest,d} = swap(bits,j);
        if (bits===dest) push(bits,mul(a,phase(-equal)));
        else {
          const [stay,hop] = turn(d,rate)[0];
          push(bits,mul(a,stay));
          push(dest,mul(a,hop));
        }
      }
      z = out;
    }
    return z;
  }
  function transpose(v,start,end) {
    const edges = Array.from({length:Math.abs(start-end)},(_,i)=>Math.min(start,end)+i);
    for (const j of [...edges,...edges.slice(0,-1).reverse()]) {
      const out = new Map();
      for (const [bits,a] of v) out.set(swap(bits,j).dest,a);
      assert.equal(v.size,out.size);
      v = out;
    }
    return v;
  }
  function read(v,angle=0) {
    return [[1,0],[-1,0],[0,-1],[0,1]].map(z=>{
      const pulse = new Map();
      const applied = mul(z,phase(angle));
      for (const [bits,a] of v) pulse.set(bits,label(bits,8) ? mul(a,applied) : a);
      let yes = 0, no = 0;
      for (const [bits,a] of visit(pulse,[middle])) {
        if (label(bits,8)) yes += prob(a);
        else no += prob(a);
      }
      near(yes+no,1);
      return yes;
    });
  }
  return {visit,transpose,read,word};
}

const even = [0,2,4,6,8,10,12,14], odd = [1,3,5,9,11,13];
const start = new Map([[packed,[1,0]]]);
function filtered(device,source,equal,expected) {
  const {visit,transpose,read} = device;
  for (const [left,right] of routes) {
    const place = v => transpose(transpose(v,7,path.indexOf(left)),8,path.indexOf(right));
    let state = place(source);
    const moved = packed^(1<<path.indexOf(left))^(1<<path.indexOf(right));
    assert.ok(state.size===2 && state.has(packed) && state.has(moved));
    const rows = new Map();
    for (let t=0; t<=530; t++) {
      if (t<=19 || t>=512) rows.set(t,read(place(state)));
      if (t<530) state = visit(state,even,g,equal);
    }
    // Six fair four-way choices. Sum raw terminal probabilities over all
    // 4^6 histories rather than applying a frequency-space window.
    const banks = [0,1,512].map(offset=>{
      const answer = [0,0,0,0];
      for (let toss=0; toss<4096; toss++) {
        let delay = offset;
        for (let j=0; j<12; j+=2) delay += (toss>>j)&3;
        rows.get(delay).forEach((p,i)=>{ answer[i] += p/4096; });
      }
      return answer;
    });
    check(banks,expected);
  }
}

// Find the finite ends without the measured moment pencil. Compute the eight
// power traces on sharp placements. The characteristic polynomial on the unit
// circle, divided by its central phase, is real and has eight sign changes.
function bottom(device,arm) {
  const {visit} = device;
  const trace = Array.from({length:9},()=>[0,0]);
  for (let site=0; site<8; site++) {
    const bits = packed^(1<<(arm ? 7 : 7-site))^(1<<(arm ? 8+site : 8));
    let state = new Map([[bits,[1,0]]]);
    for (let n=1; n<=8; n++) {
      for (const layer of [even,odd]) state = visit(state,layer.filter(i=>Number(i>7)===arm));
      trace[n] = add(trace[n],state.get(bits));
    }
  }
  const coeff = [[1,0]];
  for (let n=1; n<=8; n++) {
    let c = [0,0];
    for (let j=1; j<=n; j++) c = add(c,mul(coeff[n-j],trace[j]));
    coeff.push(mul(c,[-1/n,0]));
  }
  near(prob(coeff[8]),1);
  const arg = Math.atan2(coeff[8][1],coeff[8][0])/2;
  function value(theta) {
    const z = phase(-theta);
    const p = coeff.reduce((s,c)=>add(mul(s,z),c));
    const [real,imag] = mul(p,phase(4*theta-arg));
    near(imag,0);
    return real;
  }
  // The trace includes two counts of the bridge and the packed price.
  const transfer = packed^(3<<middle);
  const ref = visit(visit(new Map([[transfer,[1,0]]]),[]),[]).get(transfer);
  const origin = -Math.atan2(ref[1],ref[0]);
  const roots = [];
  let a = origin-.17;
  for (let i=0; i<360; i++) {
    const b = a+.01;
    if (value(a)*value(b)<0) {
      let l = a, h = b;
      for (let j=0; j<38; j++) {
        const mid = (l+h)/2;
        if (value(mid)*value(a)>0) l = mid;
        else h = mid;
      }
      roots.push((h+l)/2-origin);
    }
    a = b;
  }
  assert.equal(roots.length,8);
  return roots[0];
}

function released(device,source,row,bank) {
  const {visit,read,transpose} = device;
  assert.equal(bank.field,row.field);
  const sweep = v=>visit(visit(v,even),odd);
  const move = (v,i,j)=>transpose(transpose(v,7,7-i),8,8+j);
  let index = 0;
  for (let i=0;i<6;i++) for (let j=0;j<6;j++) {
    const v = sweep(move(source,i,j));
    for (const a of [2,3]) for (const b of [2,3]) {
      check(read(move(v,a,b)),bank.rates[bank.index[index++]]);
    }
  }
  assert.equal(index,bank.index.length);
  // Average the terminal probabilities directly over each 64-way choice.
  let state = source, reports = [];
  for (let n=0;n<=16*63+32;n++) {
    reports.push(read(state,n*row.lowest_finite_transfer_per_sweep));
    state = sweep(state);
  }
  for (let t=0;t<16;t++) {
    reports = Array.from({length:reports.length-63},(_,i)=>
      reports[i].map((_,j)=>reports.slice(i,i+64).reduce((s,r)=>s+r[j]/64,0)));
  }
  check([reports[0],reports[32]],row.delayed);
}

function panel(row,index) {
  const f = row.field, b = row.bridge;
  assert.equal(b,-3-f);
  const base = Array.from({length:15},(_,j)=>j%2 ? b : f);
  prepare(base,row.strict);
  const device = apparatus(base);
  const {visit,read,transpose} = device;
  const source = visit(start,[middle]);
  check(read(source),row.opening);
  check(read(visit(visit(source,[]),[])),row.wait);
  check(read(visit(source,even)),row.held_one);
  check(read(visit(source,even,g/2)),row.half_exchange_one);

  // The one-link detector uses an actual crossing and an odd exchange sign.
  const delta = column(1,5,0)[5];
  const d = e=>((e+delta)**2-e**2)/108;
  const first = packed^(3<<middle);
  const localTurn = visit(new Map([[first,[1,0]]]),[8]);
  const stay = localTurn.get(first), hop = localTurn.get(first^(3<<8));
  check([prob(hop),prob(add(stay,mul([-1,0],hop)))/2],row.local);
  const ports = [[2,2],[3,3],[2,4],[3,1]].map(([i,j])=>{
    let v = transpose(source,8,8+i);
    for (const layer of [even,odd]) v = visit(v,layer.filter(t=>t>middle));
    return read(transpose(v,8,8+j));
  });
  check(ports,row.ports);
  filtered(device,source,0,row.filtered);
  const lowest = bottom(device,0)+bottom(device,1)+2*d(b);
  assert.ok(Math.abs(lowest-row.lowest_finite_transfer_per_sweep)<1e-8);
  inside(lowest,row.finite.angle);
  released(device,source,row,motion.panels[index]);

  const w = Math.hypot(g,d(f)/2), h = w-g;
  const inertia = Math.sin(2*w)/prob(hop);
  const r = row.reading;
  for (const interval of [r.local_gap,r.clock_gap,r.mobile_gap]) inside(2*h,interval);
  inside(d(b),r.bridge);
  inside(h,r.half_gap);
  inside(0,r.extra_pair_price);
  inside(inertia,r.predicted_inertia);
  inside(inertia,r.transferred_inertia);
  if (f===-1) {
    filtered(device,source,data.equal_price,data.equal_filtered);
    inside(2*(h+data.equal_price),data.equal_gap);
    assert.ok(data.equal_gap[0]>r.clock_gap[1]);
  }
}

assert.deepEqual(data.panels.map(row=>row.field),[-1,-2,0,-3]);
data.panels.forEach(panel);
assert.equal(comparisons,4*(34+144*4+8)+5*16*12);
console.log('Collider charge gap verified on four fields, 16 placements and the equal-price control');

// Two negative arrivals. Use conditioned first signs (+,+) and recover the
// joint return from its two extreme amplitudes independently of the pulses.
const joint = JSON.parse(readFileSync(new URL('two_lowers.json', import.meta.url)));
assert.equal(joint.manifest_sha256,data.manifest_sha256);
assert.equal(joint.archive_sha256,data.archive_sha256);
assert.deepEqual(joint.path,path);
const ready = packed^(1<<6)^(1<<11);
assert.deepEqual(path.map((_,j)=>label(ready,j)),joint.labels);
const conj = ([x,y])=>[x,-y];
for (const setup of joint.settings) {
  const base = path.slice(1).map((_,i)=>i%2 ? -3-setup.field : setup.field);
  const initial = setup.routed ? packed : ready;
  prepare(base,setup.strict,initial);
  const {visit,transpose,word} = apparatus(base,initial);
  if (setup.routed) assert.ok(transpose(start,6,11).has(ready));
  assert.deepEqual(word(ready).fields,setup.writes);
  const cases = setup.trials.map(t=>[t,0]);
  if (setup.field===-1 && !setup.routed) cases.push([joint.changed,joint.extra]);
  for (const [t,extra] of cases) for (let k=0;k<4;k++) {
    const [a,b] = t.sites, left = a+(k>>1), right = b+(k&1);
    const change = (1<<7)^(1<<left)^(1<<11)^(1<<right);
    const state = new Map([ready,ready^(3<<7),ready^(3<<11),ready^(3<<7)^(3<<11)]
      .map(bits=>[bits,[.5,0]]));
    let active = transpose(transpose(state,8,left),12,right), idle = active;
    const overlap = v=>mul([4,0],mul(v.get(ready^change),conj(v.get(ready))));
    let series = [];
    for (let n=0;n<=joint.lag+3*joint.delay_sums;n++) {
      series.push(mul(overlap(active),conj(overlap(idle))));
      active = visit(active,t.sites);
      if (extra) for (const [bits,v] of active) {
        if (!label(bits,7) && !label(bits,11)) active.set(bits,mul(v,phase(-extra)));
      }
      idle = visit(idle,[]);
    }
    for (let i=0;i<joint.delay_sums;i++) {
      series = series.slice(3).map((_,j)=>mul([.25,0],series.slice(j,j+4).reduce(add)));
    }
    check([0,1,joint.lag].map(n=>series[n].map(x=>.5+x/16)),t.banks[k]);
  }
}
assert.equal(comparisons,3432+9*4*3*2);
console.log('Two negative arrivals verified on both exterior preparations');

// The pulse and the two free sweeps. Apply each whole swap to the actual
// launch columns, including the reversal used for a positive increment.
const push = JSON.parse(readFileSync(new URL('source_push.json', import.meta.url)));
assert.equal(push.manifest_sha256,data.manifest_sha256);
assert.equal(push.archive_sha256,data.archive_sha256);
assert.deepEqual(push.path,path);
assert.deepEqual(push.pulses,[1,2,3,4]);
assert.equal(push.high_price,.01);
for (const row of [...push.panels,push.high,push.reduced]) {
  const base = path.slice(1).map((_,i)=>i%2 ? -3-row.field : row.field);
  prepare(base,push.panels.find(p=>p.field===row.field).strict);
  const {visit,transpose,word} = apparatus(base);
  const rate = row===push.reduced ? Math.PI/5 : g;
  const place = j=>packed^(1<<7)^(1<<j);
  function kick(v,n) {
    const route = [];
    if (n>0) for (const j of [8,9,10,11]) route.push([j,22-j+2*(j%2)]);
    for (let j=7;j<15;j++) route.push([j,j+1]);
    if (n) route.push([6,15]);
    for (const [a,b] of route) v = transpose(v,a,b);
    for (let i=0;i<2*Math.max(1,Math.abs(n));i++) {
      v = visit(v,[]);
      if (row===push.high) for (const [bits,z] of v) {
        const cost = word(bits).fields.reduce((s,x)=>s+Math.max(0,Math.abs(x)-3),0);
        v.set(bits,mul(z,phase(-.01*cost)));
      }
      for (let j=7;j<15;j+=2) v = transpose(v,j,j+1);
    }
    for (const [a,b] of route.reverse()) v = transpose(v,a,b);
    return v;
  }
  for (const [n,record] of [[0,row.blank_signs],[1,row.push_signs]]) {
    for (let j=8;j<14;j++) {
      const v = kick(new Map([j,j+2].map(i=>[place(i),[Math.SQRT1_2,0]])),n);
      check([[1,0],[0,-1]].map(z=>
        prob(add(v.get(place(j)),mul(z,v.get(place(j+2)))))/2),record);
    }
  }
  // Average the raw detector frequencies. Preserve the integer delay
  // multiplicities independently of the Python density calculation.
  assert.equal(push.delay_sums,24);
  let weights = [1];
  for (let j=0;j<24;j++) {
    const next = Array(weights.length+3).fill(0);
    weights.forEach((v,i)=>{ for (let l=0;l<4;l++) next[i+l]+=v; });
    weights = next;
  }
  assert.equal(weights.reduce((a,b)=>a+b),4**24);
  function flight(n) {
    const out = [];
    for (const size of [1,2]) {
      let cell = new Map([[place(8),[1/Math.sqrt(size),0]]]);
      if (size===2) cell.set(place(9),[Math.SQRT1_2,0]);
      const readings = [0,0];
      for (const weight of weights) {
        const state = new Map();
        for (const [bits,z] of cell) {
          const site = label(bits,8) ? 8 : 9;
          for (let j=0;j<4;j++) state.set(place(site+2*j),mul([.5,0],z));
        }
        let v = kick(state,n);
        for (let t=0;t<2;t++) {
          for (const group of [even,odd]) v = visit(v,group.filter(j=>j>7),rate);
          let yes=0, no=0;
          for (const [bits,z] of v) {
            if (bits>>12) yes+=prob(z);
            else no+=prob(z);
          }
          near(yes+no,1);
          readings[t]+=yes*weight/4**24;
        }
        cell = visit(cell,[8],rate);
      }
      out.push(readings);
    }
    return [out[0][0],out[1][0],out[0][1],out[1][1]];
  }
  check(flight(0),row.blank);
  push.pulses.forEach((n,j)=>check([flight(n),flight(-n)],row.readings[j]));
}
assert.equal(comparisons,3648+6*(24+36));
console.log('Charge-only recoil verified at both stops and both impulse signs');

// Replay all waiting counts and the physical receiver in reverse order.
const send = JSON.parse(readFileSync(new URL('send_line.json', import.meta.url)));
assert.equal(send.charge_sha256,
  digest(readFileSync(new URL('source_push.json', import.meta.url),'utf8').replaceAll('\r\n','\n')));
assert.equal(send.manifest_sha256,data.manifest_sha256);
assert.equal(send.archive_sha256,data.archive_sha256);
for (const row of send.panels) {
  const {visit} = apparatus(path.slice(1).map((_,i)=>i%2 ? -3-row.field : row.field));
  const place = j=>packed^(1<<7)^(1<<j);
  const hits = (v,j)=>prob(v.get(place(j))??[0,0]);
  const recipe = row.waits.flatMap(n=>[true,...Array(n).fill(false)]);
  const reverse = recipe.slice().reverse();
  function observe(start,marked,equal) {
    const initial = visit(new Map([[place(start),[1,0]]]),[8],g,equal);
    const parts = marked ? Array.from(initial,pair=>new Map([pair])) : [initial];
    const held = [0,1,2,64,512].map(()=>0);
    const far = send.sweeps.map(()=>[0,0]);
    for (let cell of parts) {
      for (const active of recipe.slice(1)) cell = visit(cell,active ? [8] : [],g,equal);
      for (const weight of [1,3,6,10,12,12,10,6,3,1]) {
        let v = cell;
        if (!equal) for (let i=0;i<=512;i++) {
          const index = [0,1,2,64,512].indexOf(i);
          if (index!==-1) held[index]+=hits(v,8)*weight/64;
          v = visit(v,[8]);
        }
        v = cell;
        for (let t=1;t<=64;t++) {
          for (const group of [even,odd]) v = visit(v,group.filter(j=>j>7),g,equal);
          const index = send.sweeps.indexOf(t);
          if (index===-1 || (equal && t<64)) continue;
          let last = v;
          for (const active of reverse) last = visit(last,active ? [14] : [],g,equal);
          for (let j=0;j<2;j++) far[index][j]+=hits(last,14+j)*weight/64;
        }
        cell = visit(cell,[8],g,equal);
      }
    }
    return {held,far};
  }
  for (const [j,report] of row.reports.entries()) {
    const site = 8+(row.lower_start^(j%2));
    const {held,far} = observe(site,j>=2,0);
    check(held,report.inner);
    check(far,report.far);
    if (j<2) check(observe(site,false,.2).far.at(-1),row.equal_price[j]);
  }
}
assert.equal(comparisons,4008+4*(4*19+4));
console.log('Localized launches, marks and terminal comparisons verified');

// The pulse at 1950 and the record choice at a distant inner holder.
// Sum final probabilities on the two recorded branches separately.
const echo = JSON.parse(readFileSync(new URL('round_trip.json', import.meta.url)));
assert.equal(echo.inputs.send_line,
  digest(readFileSync(new URL('send_line.json', import.meta.url),'utf8').replaceAll('\r\n','\n')));
assert.equal(echo.sender,path[8]);
assert.equal(echo.manifest_sha256,data.manifest_sha256);
for (const [i,row] of send.panels.entries()) {
  const panel = echo.panels[i];
  assert.equal(panel.field,row.field);
  const {visit} = apparatus(path.slice(1).map((_,j)=>j%2 ? -3-row.field : row.field));
  const place = j=>packed^(1<<7)^(1<<j);
  const hit = (v,j)=>prob(v.get(place(j))??[0,0]);
  const a = even.filter(j=>j>7), b = odd.filter(j=>j>7);
  let launch = new Map([[place(8+row.lower_start),[1,0]]]);
  for (const n of row.waits) {
    launch = visit(launch,[8]);
    for (let j=0;j<n;j++) launch = visit(launch,[]);
  }
  for (const [index,trial] of panel.trials.entries()) {
    const n = index+1, site = 8+2*n;
    assert.equal(trial.receiver,path[site]);
    assert.equal(trial.counts,4*n+3);
    function leg(v) {
      for (let j=0;j<n;j++) v = visit(visit(v,a),b);
      return v;
    }
    const home = v=>hit(visit(leg(visit(v,[])),a),8);
    for (const [k,sign] of [-1,1].entries()) {
      let cell = launch;
      const out = [0,0,0];
      for (const weight of [1,3,6,10,12,12,10,6,3,1]) {
        const pulse = new Map(cell);
        pulse.set(place(8),mul(cell.get(place(8)),[0,sign]));
        const arrived = leg(visit(pulse,[]));
        const yes = new Map([[place(site),arrived.get(place(site))]]);
        const no = new Map(arrived);
        no.delete(place(site));
        const rates = [hit(arrived,site),home(arrived),home(yes)+home(no)];
        rates.forEach((v,j)=>{ out[j]+=weight*v/64; });
        cell = visit(cell,[8]);
      }
      check(out,trial.rates[k]);
    }
  }
}
assert.equal(comparisons,4328+4*3*2*3);
console.log('Outward signal and return to 1950 verified');
// Include the neutral upper at 1948. Its occupation follows by conservation.
// Read its sign with the neutral end at the receiver after the charge question.
const tag = JSON.parse(readFileSync(new URL('companion.json', import.meta.url)));
assert.equal(tag.launch_sha256,
  digest(readFileSync(new URL('send_line.json', import.meta.url),'utf8').replaceAll('\r\n','\n')));
assert.equal(tag.reference,donor);
assert.deepEqual(tag.receiver,path.slice(-2));
assert.deepEqual(tag.stops,[3,6,8,25,27]);
for (const [i,row] of send.panels.entries()) {
  const panel = tag.panels[i];
  assert.equal(panel.field,row.field);
  const {visit} = apparatus(path.slice(1).map((_,j)=>j%2 ? -3-row.field : row.field));
  const recipe = row.waits.flatMap(n=>[true,...Array(n).fill(false)]);
  const reverse = recipe.slice().reverse();
  for (const trial of panel.trials) {
    const n = trial.uppers;
    const patterns = n===1 ? [[0,0,0,1]] :
      [[0,1,2,1],[1,2,0,1],[2,0,1,1],[1,0,2,-1],[0,2,1,-1],[2,1,0,-1]];
    let cell = new Map();
    for (const [a,b,c,sign] of patterns) for (const side of n===1 ? [1] : [1,2]) {
      const pair = [0,side,3];
      const tail = (pair[a]<<26)|(pair[b]<<28)|(pair[c]<<30);
      const word = tail|127|(1<<(8+row.lower_start));
      const amp = sign/Math.sqrt(n===1 ? 2 : 24);
      cell.set(word,[amp,0]);
      cell.set(word|(1<<(25-row.lower_start)),[-amp,0]);
    }
    for (const active of recipe) cell = visit(cell,active ? [8] : []);
    const records = tag.stops.map(()=>[0,0,0,0]);
    function sign(v,j) {
      let total = 0, minus = 0;
      for (const [bits,z] of v) {
        total += prob(z);
        let ref = n;
        for (let k=8;k<16;k++) if (label(bits,k)===4) ref--;
        assert.ok(ref===0 || ref===1);
        assert.notEqual(label(bits,j),5);
        if (ref===1 && label(bits,j)===0) {
          const other = v.get(bits^(1<<(16+j)))??[0,0];
          minus += prob(add(z,mul(other,[-1,0])))/2;
        }
      }
      return [total,minus];
    }
    for (const weight of [1,3,6,10,12,12,10,6,3,1]) {
      let v = cell;
      for (let t=1;t<=tag.stops.at(-1);t++) {
        v = visit(visit(v,[8,10,12,14]),[9,11,13]);
        const stop = tag.stops.indexOf(t);
        if (stop===-1) continue;
        const here = new Map(), away = new Map();
        for (const [bits,z] of v) (bits & (3<<14) ? here : away).set(bits,z);
        let w = here;
        for (const active of reverse) w = visit(w,active ? [14] : []);
        const hit = new Map([...w].filter(([bits])=>label(bits,14+row.lower_start)===5));
        const values = [...sign(hit,15-row.lower_start),...sign(away,15)];
        values.forEach((value,k)=>{ records[stop][k]+=weight*value/64; });
      }
      cell = visit(cell,[8]);
    }
    check(records,trial.records);
  }
}
assert.equal(comparisons,4400+4*2*5*4);
console.log('Reference signs on arrivals and misses verified');
console.log(comparisons,'probability comparisons, maximum absolute difference',worst);
