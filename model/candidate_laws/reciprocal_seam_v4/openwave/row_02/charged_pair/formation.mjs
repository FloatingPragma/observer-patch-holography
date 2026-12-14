// Recompute the local charge reports with independent eight-position walks.
import assert from 'node:assert/strict';

const add = ([a,b],[x,y]) => [a+x,b+y];
const mul = ([a,b],[x,y]) => [a*x-b*y,a*y+b*x];
const phase = t => [Math.cos(t),Math.sin(t)];
const prob = ([a,b]) => a*a+b*b;
const check = (a,b) => assert.ok(Math.abs(a-b)<2e-10, a+' vs '+b);
const g = Math.PI/4;

export {add, mul, phase, prob, turn};

function turn(d, rate=g) {
  const w = Math.hypot(rate,d/2), t = Math.sin(w)/w;
  const z = phase(-rate-d/2), c = Math.cos(w);
  const x = mul(z,[0,rate*t]);
  return [[mul(z,[c,d*t/2]),x], [x,mul(z,[c,-d*t/2])]];
}

function arm(d, live, rate) {
  let v = Array.from({length:8},(_,j)=>[Number(j===0),0]);
  return (position=0) => {
    const start = v[position];
    for (const layer of [0,1]) {
      const out = v.map((a,i)=>mul(a,phase(-d*(i%2))));
      if (live) {
        const matrix = turn(d, rate);
        for (let j=layer; j<7; j+=2) {
          const a = j+layer, b = j+1-layer;
          for (const [i,row] of [[a,matrix[0]],[b,matrix[1]]]) {
            out[i] = add(mul(row[0],v[a]),mul(row[1],v[b]));
          }
        }
      }
      v = out;
    }
    return start;
  };
}

function observe(panel, left, right, rate=g) {
  const d = e=>((e+3)**2-e**2)/108;
  const edge = d(panel.bridge);
  const l = arm(d(panel.field),left,rate), r = arm(d(panel.field),right,rate);
  const [[a,b],[,c]] = turn(edge);
  const second = prob(turn(d(panel.bridge+3))[1][0]);
  return (n,angle=0) => {
    const x = l(), y = r();
    const both = mul(mul(x,y),phase(n*(angle-2*edge)));
    const other = prob(b)*(1-prob(x))*(prob(y)+second*(1-prob(y)));
    return [[1,0],[-1,0],[0,-1],[0,1]].map(z=>
      other+prob(mul(b,add(a,mul(c,mul(both,z))))));
  };
}

export function replay(data, linked, column, charge, owners) {
  const path = data.holders;
  assert.equal(new Set(path).size,16);
  assert.equal(data.counts_per_sweep,2);
  for (const t of [0,4]) {
    assert.deepEqual(column(1,5,t).slice(0,2),[t,5]);
    assert.equal(column(1,5,t)[5],3);
    assert.equal(column(1,t,5)[5],-3);
  }
  assert.equal(charge(4),0);
  assert.equal(charge(5),-3);
  for (const i of [1,2,3]) assert.equal(charge(i),1);
  for (const p of data.panels) {
    assert.ok(linked(path[7],data.donor) && linked(data.donor,path[7]));
    const arrival = [];
    for (let j=0; j<4; j++) {
      const [x,y,sign,collar,contrast,write] = column(0,0,6,j);
      assert.equal(contrast,-2);
      const e = p.strict.incoming+write;
      arrival.push([collar,x,e,sign**2/4]);
      assert.equal(e+(x===4 ? column(1,x,y)[5] : 0),p.strict.final);
    }
    assert.deepEqual(arrival.sort(),p.strict.reports.slice().sort());
    assert.ok(p.balance.fixed.some(([a,b,e])=>a===path[7] && b===data.donor && e===p.strict.final));
    const balance = new Int32Array(owners);
    function write(a,b,e) {
      assert.ok(linked(a,b) && linked(b,a));
      balance[a] += e;
      balance[b] -= e;
    }
    for (const link of p.balance.fixed) write(...link);
    for (const [a,t] of p.balance.held) balance[a] -= charge(t);
    for (let j=0; j<15; j++) {
      if (j<8) balance[path[j]] -= charge(5);
      write(path[j],path[j+1],j===7 ? p.bridge : j%2 ? -3-p.field : p.field);
    }
    assert.ok(balance.every(v=>v===0));
    const right = arm(((p.field+3)**2-p.field**2)/108,true,g);
    for (let j=0; j<data.delivery_sweeps; j++) right();
    const reached = p.launch_transfer*prob(right(7));
    for (const record of p.far_end) {
      check(record.charged,reached);
      check(record.occupied,record.neutral===0 ? reached : 1);
    }
    const d = e=>((e+3)**2-e**2)/108;
    const edge = d(p.bridge), [[a,b],[,c]] = turn(edge);
    const [[even],[hop,odd]] = turn(d(p.field));
    const elements = [even,odd,hop,hop].map(t=>mul(mul(t,t),phase(-2*edge)));
    for (const [i,t] of elements.entries()) {
      const row = [[1,0],[-1,0],[0,-1],[0,1]].map(z=>
        prob(mul(b,add(a,mul(c,mul(t,z))))));
      row.forEach((v,j)=>check(v,p.interior[i][j]));
    }
    for (const [i,bank] of p.idle_left_right.entries()) {
      const stop = observe(p,i===1,i===2);
      for (const [n,row] of bank.entries()) stop(n).forEach((a,j)=>check(a,row[j]));
    }
    for (const [rate,row] of [[g,p.registered],[g/2,p.half_exchange]]) {
      const stop = observe(p,true,true,rate);
      stop(0);
      stop(1).forEach((a,j)=>check(a,row[j]));
    }
    // Average over successive uniform choices directly, with no delay polynomial.
    const stop = observe(p,true,true);
    const count = data.repeats*(data.width-1)+data.lag+1;
    let reports = Array.from({length:count},(_,n)=>stop(n,p.prediction.target));
    for (let t=0; t<data.repeats; t++) {
      reports = Array.from({length:reports.length-data.width+1},(_,n)=>{
        const block = reports.slice(n,n+data.width);
        return reports[n].map((_,j)=>block.reduce((s,row)=>s+row[j],0)/data.width);
      });
    }
    for (const [i,n] of [0,data.lag].entries()) reports[n].forEach((a,j)=>check(a,p.both[i][j]));
  }
}

// Enumerate tagged routes. Erase the tags before asking for the same two charges.
export function returnTest(data, source, column) {
  const [d,c,a] = source.holders.slice(6,9), b = source.donor;
  assert.deepEqual(data.neutral_seats,[a,b,source.holders[9]]);
  assert.equal(data.centre,c);
  assert.deepEqual(data.terminal_lower,[c,d]);
  assert.deepEqual(data.contacts,[a,b,d,a,b,d,b,a]);
  assert.deepEqual(data.after_counts,[[1,c],[4,a],[5,c]]);
  const marks = new Map(data.after_counts);
  const gates = [a,b,d];
  for (const [i,p] of data.panels.entries()) {
    const prep = source.panels[i];
    assert.deepEqual([p.field,p.bridge],[prep.field,prep.bridge]);
    assert.deepEqual(p.outward,[prep.bridge,prep.strict.final,0-prep.field]);
    for (const [name,rate] of [['registered',g],['half_exchange',g/2]]) {
      const paths = [];
      function visit(n,pos,field,amp,degree,locked,mark,empty) {
        if (n===8) {
          if (pos.includes(c) && pos.includes(d)) {
            assert.deepEqual(field,p.outward);
            paths.push({amp,degree,locked,mark,empty,odd:pos[0]===d});
          }
          return;
        }
        const leaf = data.contacts[n], k = gates.indexOf(leaf);
        const x = pos.includes(c) ? 5 : 0, y = pos.includes(leaf) ? 5 : 0;
        const delta = column(1,x,y)[5], e = field[k];
        const staticPhase = phase(-field.reduce((sum,t)=>sum+t*t,0)/108);
        const branch = x===y ? [[1,0]] : turn(((e+delta)**2-e*e)/108,rate)[0];
        for (const [move,value] of branch.entries()) {
          const out = !move ? pos : pos.map(j=>j===c ? leaf : j===leaf ? c : j);
          const links = [...field];
          if (move) links[k] += delta;
          visit(n+1,out,links,mul(amp,mul(staticPhase,value)),
            degree+Number(out.includes(marks.get(n+1))),locked+Number(!delta),
            n===0 ? Number(out.includes(c)) : mark,empty+Number(x+y===0));
        }
      }
      visit(0,[c,d],p.outward,[1,0],0,0,0,0);
      assert.equal(paths.length,11);
      for (let j=0; j<7; j++) {
        const sums = [[0,0],[0,0]];
        let odd = [0,0], disguised = [0,0], neutral = [0,0];
        for (const path of paths) {
          const z = mul(path.amp,phase(2*Math.PI*j*path.degree/7));
          sums[path.mark] = add(sums[path.mark],z);
          const tagged = path.odd ? mul(z,[-1,0]) : z;
          odd = add(odd,tagged);
          neutral = add(neutral,mul(tagged,phase(-2*rate*path.empty)));
          disguised = add(disguised,mul(tagged,phase(Math.PI*path.locked/2)));
        }
        check(prob(add(...sums)),p[name][j]);
        if (rate!==g) {
          check(prob(neutral),p.neutral_half[j]);
        } else {
          const plus = prob(add(...sums)), minus = prob(neutral);
          check(plus,p.neutral.even[j]);
          check(minus,p.neutral.ab[j]);
          check((plus+minus)/2,p.neutral.quarter[j]);
          for (const pair of ['ae','be']) check((3*plus+minus)/4,p.neutral[pair][j]);
          check(prob(odd),p.odd[j]);
          check(prob(disguised),p.disguised[j]);
          check(prob(sums[0])+prob(sums[1]),p.marked[j]);
        }
      }
    }
  }
}
