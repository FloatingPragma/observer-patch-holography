// Check the changed support directly on local histories before Collider delivery.
import {strict as assert} from 'node:assert';

export function verifyReturns(log, codes, key) {
  const {partners, ballots, neighbors, initial_loads: home} = log;
  const n = home.length, k = 3*log.passes;
  const price = {return: 0, test: 0.25}[key.split('-').at(-1)];
  assert.equal(typeof price, 'number');
  assert.equal(log.pair_price, price);
  assert.equal(codes.length, n*k);
  assert.equal(log.comparisons_per_observer, k);
  let lost = 0, created = 0;
  const ends = new Uint8Array(log.passes+1);
  for (let i = 0; i < n; ++i) {
    assert.deepEqual(partners[i], [...neighbors[i]].sort((a,b) => ballots[b]-ballots[a]));
    let load = home[i];
    ends[0] |= load === 0 ? 1 : load === 2 ? 2 : 0;
    for (let c = 0; c < k; ++c) {
      const v = codes[i*k+c], j = partners[i][c%3];
      const a = Math.floor(v/27), b = Math.floor(v/9)%3;
      const x = Math.floor(v/3)%3, y = v%3;
      assert(v <= 80 && a === load && a+b === x+y && Math.abs(x-a) <= 1);
      const other = j*k + (c-c%3) + partners[j].indexOf(i);
      assert.equal(codes[other], 27*b+9*a+3*y+x);
      if (a === 0 && b === 2 && x === 1) ++lost;
      if (a === 1 && b === 1 && x !== y) {
        assert(c >= 3);
        assert.equal(codes[i*k+c-3], 27*x+9*y+4);
        if (x === 0) ++created;
      }
      load = x;
      if (c%3 === 2) ends[(c+1)/3] |= x === 0 ? 1 : x === 2 ? 2 : 0;
    }
    assert.equal(load, log.final_loads[i]);
  }
  assert.deepEqual([...ends], log.stop_flags);
  assert.equal(ends.findIndex(x => x !== 3), log.passes);
  assert.equal(lost, log.strict_repairs);
  assert.equal(created, log.created_pairs);
}
