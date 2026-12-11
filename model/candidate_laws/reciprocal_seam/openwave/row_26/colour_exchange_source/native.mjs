// Run the signed Collider material columns and the reciprocal electric pilot heads.
import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [option, root] = process.argv.slice(2);
assert.equal(option, "--collider");
const job = JSON.parse(readFileSync(0, "utf8"));
const source = resolve(root, "docs/LSS/electric-field.js");
const bytes = readFileSync(resolve(root, "docs/LSS/engine/lss.wasm"));
const sha = bytes => createHash("sha256").update(bytes).digest("hex");
assert.equal(sha(bytes), job.wasm_sha256);
assert.equal(sha(readFileSync(source, "utf8").replaceAll("\r\n", "\n")), job.reader_sha256);
const {ElectricField, materialTerms, rational, showFraction} = await import(pathToFileURL(source).href);
const native = (await WebAssembly.instantiate(bytes)).instance.exports;
const scalar = s => rational(...String(s).split("/").map(BigInt));
const neg = f => rational(-f.n, f.d);
const minus = (a,b) => rational(a.n*b.d-b.n*a.d, a.d*b.d);
const Q = stock => native.electric_charge_thirds(stock);
const rim = job.ring, [receive, launch] = job.faces_receiver_launch;
const edges = job.edges;
const circuit = face => face.map((a,j) => [a,face[(j+1)%face.length]]);
const initial = edges.map(([a,b],j) => [a,b,scalar(job.initial_outward_thirds[j])]);
const units = Array.from({length:7}, (_,i) => Q(i));
assert.deepEqual(units, [0,1,1,1,0,-3,-3]);

const columns = [];
for (const operation of ["repair","exchange","withhold"]) {
  for (const left of [1,2,3]) for (const right of [1,2,3]) {
    const terms = materialTerms(native, operation, left, right);
    const out = operation === "exchange" ? [right,left] : [left,right];
    assert.deepEqual(terms, [{left:out[0],right:out[1],amplitudeHalves:2,coin:null,collar:null,changeThirds:0}]);
    const [term] = terms;
    columns.push([operation,left,right,term.left,term.right,term.amplitudeHalves,term.coin,term.collar,term.changeThirds]);
  }
}
function makeStocks(g,b) {
  const stocks = new Map(job.stocks_before_colour_assignment.map(([a,s])=>[BigInt(a),s]));
  stocks.set(BigInt(rim[g]),2);
  stocks.set(BigInt(rim[b]),3);
  return stocks;
}
function gauss(field,stocks) {
  for (const [a,stock] of stocks) assert.deepEqual(field.enclosed([a]), rational(Q(stock)));
}
function getPair(field,a,b) {
  const f = field.read(a,b);
  assert.deepEqual(field.read(b,a), neg(f));
  return f;
}
function change(field,stocks,op,a,b) {
  const receipt = field.compare(native,op,stocks,a,b,0);
  assert.equal(receipt.term.amplitudeHalves,2);
  assert.equal(receipt.term.coin,null);
  assert.equal(receipt.term.collar,null);
  assert.deepEqual(receipt.peer, neg(receipt.outward));
  assert.equal(receipt.term.changeThirds, Q(receipt.term.left) - Q(receipt.before[0]));
  return receipt.term.changeThirds;
}
let ringChecks = 0;
const panelInputs = {sham:[0,0,false],mark:[1,0,false],reverse:[-1,0,false],
                     delay:[1,1,false],shutter:[1,0,true]};
const first = new Map();
const pilots = {};
const allEndpointHashes = {};
const fingerprints = new Map();
for (let green=0; green<rim.length; green++) for (let blue=0; blue<rim.length; blue++) {
  if (green===blue) continue;
  const stocks = makeStocks(green,blue);
  const word = rim.map(a => stocks.get(BigInt(a))).join("");
  fingerprints.set(word, {});
  const original = new Map(stocks);
  const calibration = new ElectricField(edges,[receive,launch],initial);
  for (const [a,b] of circuit(rim)) {
    for (const op of ["repair","withhold","exchange","exchange"]) {
      const was = [stocks.get(BigInt(a)),stocks.get(BigInt(b))];
      assert.equal(change(calibration,stocks,op,a,b),0);
      assert.deepEqual([stocks.get(BigInt(a)),stocks.get(BigInt(b))],op==="exchange"?was.reverse():was);
      ringChecks++;
    }
    assert.deepEqual(stocks,original);
  }
  gauss(calibration,stocks);
  for (const [name,[sign,when,shutter]] of Object.entries(panelInputs)) {
    const field = new ElectricField(edges,shutter ? [launch] : [receive,launch],initial);
    const start = job.head_pairs_receive_shared_launch.map(([a,b])=>getPair(field,a,b));
    const records = [], full = [];
    for (let t=0; t<=4; t++) {
      if (sign && t===when) {
        const path = sign>0 ? launch : [launch[0],...launch.slice(1).reverse()];
        for (const [a,b] of circuit(path)) assert.equal(change(field,stocks,"exchange",a,b),3);
        assert.deepEqual(stocks,original);
      }
      gauss(field,stocks);
      records.push(job.head_pairs_receive_shared_launch.map(([a,b],i)=>
        showFraction(minus(getPair(field,a,b),start[i]))));
      full.push(edges.map(([a,b])=>showFraction(getPair(field,a,b))));
      if (t<4) field.step(rational(1,3));
    }
    const fingerprint = sha(JSON.stringify(full));
    fingerprints.get(word)[name] = fingerprint;
    if (!first.has(name)) {
      first.set(name,full);
      pilots[name]=records;
      allEndpointHashes[name]=fingerprint;
    } else {
      assert.deepEqual(full,first.get(name));
      assert.deepEqual(records,pilots[name]);
    }
  }
}
// Lift the native signed columns linearly. A quarter exchange is (I+iS)/sqrt(2).
// Integer real and imaginary parts share one denominator within a given booking.
const coherentRecords = [];
for (let blue=2; blue<rim.length; blue++) for (const sign of [1,-1]) {
  const source = green => rim.map((_,i)=>i===green ? 2 : i===blue ? 3 : 1).join("");
  let amplitudes = new Map([[source(1),[1,0]],[source(0),[sign,0]]]);
  let denominator = 2;
  for (let a=0; a<rim.length; a++) {
    const b = (a+1)%rim.length, next = new Map();
    function add(word,re,im) {
      const [x,y] = next.get(word) ?? [0,0];
      next.set(word,[x+re,y+im]);
    }
    for (const [word,[re,im]] of amplitudes) {
      const [s] = materialTerms(native,"exchange",Number(word[a]),Number(word[b]));
      assert.equal(s.changeThirds,0);
      const output = [...word];
      output[a]=s.left;
      output[b]=s.right;
      add(word,re,im);
      add(output.join(""),-im*s.amplitudeHalves/2,re*s.amplitudeHalves/2);
    }
    amplitudes=next;
    denominator*=2;
  }
  const greenWeights = Array(rim.length).fill(0);
  for (const panel of Object.keys(panelInputs)) {
    const recordWeights = new Map();
    for (const [word,[re,im]] of amplitudes) {
      const weight=re*re+im*im;
      if (!weight) continue;
      if (panel==="sham") greenWeights[word.indexOf("2")]+=weight;
      const fieldRecord=fingerprints.get(word)[panel];
      recordWeights.set(fieldRecord,(recordWeights.get(fieldRecord) ?? 0)+weight);
    }
    assert.deepEqual([...recordWeights],[[allEndpointHashes[panel],denominator]]);
  }
  coherentRecords.push({blue,sign,denominator,terminal_green_position_weights:greenWeights});
}
process.stdout.write(JSON.stringify({
  charge_thirds:units, colour_words:rim.length*(rim.length-1),
  ordered_colour_columns_op_in_out_amplitude_halves_coin_collar_delta:columns,
  ring_gate_receipts:ringChecks, pilots, absolute_endpoint_traces_sha256:allEndpointHashes,
  coherent_quarter_exchange_sweep:coherentRecords
}));
