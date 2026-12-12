// Complete sharp columns of the five-site comparison. Phases and parity probes are in minima.py.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
import {resolve} from 'node:path';

const root = resolve(process.argv[2], 'docs/LSS');
const wasm = readFileSync(resolve(root, 'engine/lss.wasm'));
const modulePath = resolve(root, 'electric-field.js');
const api = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, rational, materialTerms} = await import(pathToFileURL(modulePath));
const hash = b => createHash('sha256').update(b).digest('hex');
const input = readFileSync(new URL('fixture.json', import.meta.url));
const {path, reference_routes: routes, loops, schedule} = JSON.parse(input);
const references = routes.map(r => r.at(-1));
const centre = path[2];
const bonds = new Map();
const walk = route => route.slice(1).map((b,i) => [route[i],b]);
for (const route of [...routes, ...loops, ...schedule.map(r => r.slice(1,3))]) {
  for (const [a,b] of walk(route)) bonds.set([Math.min(a,b),Math.max(a,b)].join('/'), [a,b]);
}
const edges = [...bonds.values()];
const engine = new ElectricField(edges);
const owners = [...new Set(edges.flat())];
const stocks = new Map();
const charge = a => api.electric_charge_thirds(stocks.get(BigInt(a)));
const pairs = path.flatMap((_,i) => path.slice(i+1).map((_,j) => [i,i+j+1]));
const twice = (a,b) => {
  const {n,d} = engine.read(a,b);
  assert.equal(2n*n % d, 0n);
  return Number(2n*n/d);
};

function prepare(labels, balance) {
  for (const [a,b] of edges) engine.write(a,b,rational(0));
  for (const a of owners) stocks.set(BigInt(a), 0);
  for (const [,a,b] of schedule) for (const x of [a,b]) stocks.set(BigInt(x), 4);
  references.forEach((x,i) => stocks.set(BigInt(x), 1 + i%3));
  path.forEach((x,i) => stocks.set(BigInt(x), labels[i]));
  // Route each reading to the middle, then add divergence-free offsets in half-thirds.
  const carry = (r, delta) => {
    for (const [a,b] of walk(r)) engine.write(a,b,rational(twice(a,b)+delta,2));
  };
  for (const r of routes) carry([...r].reverse(), 2);
  for (let i=0; i<path.length; i++) {
    carry(i<2 ? path.slice(i,3) : path.slice(2,i+1).reverse(), 2*charge(path[i]));
  }
  if (balance) loops.forEach((r,i) => carry(r, [-3,3,-3,-3][i]));
  read();
}

function read() {
  const sums = new Map(owners.map(a => [a,0]));
  let square = 0;
  for (const [a,b] of edges) {
    const e = twice(a,b);
    assert.equal(e, -twice(b,a) || 0);
    sums.set(a,sums.get(a)+e);
    sums.set(b,sums.get(b)-e);
    square += e*e;
  }
  for (const [a,s] of sums) assert.equal(s,2*charge(a));
  assert.deepEqual(engine.enclosed([...path,...references.slice(0,6)]), rational(-3));
  assert.deepEqual(engine.enclosed(references.slice(6)), rational(3));
  const tips = path.flatMap((a,i) => stocks.get(BigInt(a)) === 4 ? [i] : []);
  return {uppers:tips.join(''), twice_flux:walk(path).map(([a,b])=>twice(a,b)), work_x144:square};
}

function bank(balance) {
  const words = [], snapshots = new Map();
  for (const pair of pairs) {
    prepare(path.map((_,i)=>pair.includes(i) ? 4 : 5), balance);
    words.push(read());
    snapshots.set(pair.join(''), [new Map(stocks),new Map(engine.seams)]);
  }
  function identify() {
    const {uppers} = read();
    assert.deepEqual([stocks,engine.seams],snapshots.get(uppers));
    return uppers;
  }
  const births = [0,2,4].map(single => {
    const records = [];
    for (let bits=0; bits<16; bits++) {
      const opening = [0,6,0,6,0];
      opening[single] = 5;
      prepare(opening,balance);
      const strict = [];
      let sign = 1;
      for (const [rank,a,b] of schedule) {
        const count = materialTerms(api,'repair',stocks.get(BigInt(a)),stocks.get(BigInt(b))).length;
        const pick = count===4 ? (bits >> (2*strict.length)) & 3 : 0;
        const {term} = engine.compare(api,'repair',stocks,a,b,pick);
        if (count===4) {
          strict.push([rank,term.coin]);
          sign *= term.amplitudeHalves;
        } else assert.deepEqual([term.amplitudeHalves,term.changeThirds],[2,0]);
      }
      assert.equal(strict.length,2);
      records.push([strict,identify(),sign]);
    }
    return {single,records};
  });
  const swaps = {};
  for (const [i,j] of pairs) {
    const forward = walk(path.slice(i,j+1));
    const route = [...forward,...forward.slice(0,-1).reverse()];
    swaps[''+i+j] = words.map(({uppers}) => {
      prepare(path.map((_,i)=>uppers.includes(String(i)) ? 4 : 5),balance);
      const comparison = () => {
        for (const [a,b] of route) {
          const {term} = engine.compare(api,'exchange',stocks,a,b,0);
          assert.equal(term.amplitudeHalves,2);
        }
        return identify();
      };
      const out = comparison();
      assert.equal(comparison(),uppers);
      return out;
    });
  }
  return {words,births,swaps};
}
console.log(JSON.stringify({fixture:hash(input), wasm:hash(wasm), reader:hash(readFileSync(modulePath)),
  tree:bank(false), balanced:bank(true)}));
