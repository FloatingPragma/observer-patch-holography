// Choose readers from contacts alone. Verify the lower and upper certificates
// independently of the heuristic that finds them.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { loadReplay } from './replay.mjs';

function chart({near,hand,inactive}) {
  const sink = hand.length-1, skip = new Set(inactive);
  const reach = new Set([0]);
  const peers = i => near.slice(3*i,3*i+3);
  for (const i of reach) for (const j of peers(i)) if (j !== sink) reach.add(j);
  assert.equal(reach.size,sink-skip.size);
  for (const i of reach) assert.ok(!skip.has(i));
  const rows = new Map(), covers = new Map();
  for (let b=0; b<sink; b++) {
    if (skip.has(b) || !peers(b).includes(sink)) continue;
    const row = [b,...peers(b).filter(i => i !== sink)];
    rows.set(b,row);
    for (const i of row) {
      if (!covers.has(i)) covers.set(i,[]);
      covers.get(i).push(b);
    }
  }
  const todo = new Set(rows.keys()), lower = [], panel = [];
  while (todo.size) {
    // Start from a row touching few others. Choose its busiest remaining reader.
    const options = [...todo].map(b => {
      const byReader = rows.get(b).map(i => [i,covers.get(i).filter(k => todo.has(k))]);
      const degree = new Set(byReader.flatMap(item => item[1])).size;
      byReader.sort(([i,a],[j,z]) => z.length-a.length || i-j);
      return {b,degree,pick:byReader[0]};
    });
    options.sort((a,b) => a.degree-b.degree || a.b-b.b);
    const {b,pick:[i,hit]} = options[0];
    lower.push(b);
    panel.push(i);
    for (const j of hit) todo.delete(j);
  }

  const packed = lower.flatMap(b => rows.get(b));
  assert.equal(new Set(packed).size,packed.length);
  assert.equal(new Set(panel).size,lower.length);
  const prices = [];
  let bound = 0;
  for (const [b,row] of rows) {
    const i = row.find(k => panel.includes(k));
    assert.notEqual(i,undefined);
    if (i === b) {
      peers(b).forEach((j,k) => { if (j === sink) prices.push([b,k,1]); });
    } else {
      const slot = peers(i).filter(j => j !== sink).sort((a,b) => a-b).indexOf(b);
      assert.ok(slot >= 0);
      prices.push([i,3+slot,4-row.length]);
      bound += 4-row.length;
    }
  }
  return {lower,panel,prices,bound,rows};
}

const hash = data => createHash('sha256').update(data).digest('hex');
const {ordinary} = await loadReplay(process.argv[2]);
for (const name of ['neighbours','deadline','receipt']) {
  const {opening,release} = ordinary(name);
  const {lower,panel,prices,bound,rows} = chart(opening);
  const result = release();
  const {start,tape} = result;
  const counts = new Map(panel.map(i => {
    const row = Array(6).fill(0);
    for (const op of tape.subarray(start[i],start[i+1])) row[op & 7]++;
    return [i,row];
  }));
  const measured = prices.reduce((sum,[i,op,rate]) => sum+rate*counts.get(i)[op],0);
  const active = opening.hand.length-1-opening.inactive.length;
  const total = active*(opening.stock-1);
  assert.ok(Math.abs(measured-total) <= bound);
  const {payments,hashes} = opening.reference.ordinary;
  assert.equal(result.payments,payments);
  for (const [key,digest] of Object.entries(hashes)) {
    const x = result[key];
    assert.equal(hash(Buffer.from(x.buffer,x.byteOffset,x.byteLength)),digest,key);
  }
  const receipts = prices.map(([i,op,rate]) => [i,op,rate,counts.get(i)[op]]);
  console.log(JSON.stringify({name,active,boundary:rows.size,readers:panel.length,bound,total,
                              measured,payments,tape:hashes.tape,lower,rows:[...rows.values()],receipts}));
}
