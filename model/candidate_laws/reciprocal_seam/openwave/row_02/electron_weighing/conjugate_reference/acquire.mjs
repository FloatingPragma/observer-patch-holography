import assert from "node:assert/strict";
import {createHash} from "node:crypto";
import {readFileSync, writeFileSync} from "node:fs";
import {resolve} from "node:path";
import {pathToFileURL} from "node:url";

const [root, action] = process.argv.slice(2);
assert.ok(root && ["--write", "--verify"].includes(action), "Usage: node acquire.mjs COLLIDER --verify|--write");
const digest = data => createHash("sha256").update(data).digest("hex");
const read = file => readFileSync(file, "utf8").replaceAll("\r\n", "\n");
const cameraText = read(new URL("../../../row_04/phase-aperture.json", import.meta.url));
const cameraHash = digest(cameraText);
assert.equal(cameraHash, "de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020");
const camera = JSON.parse(cameraText);
const manifestText = read(new URL("../../../../runs/level202-r7904/manifest.json", import.meta.url));
assert.equal(digest(manifestText), camera.manifest_sha256);
const source = JSON.parse(read(new URL("../native.json", import.meta.url)));
assert.equal(camera.manifest_sha256, source.manifest_sha256);
const wasm = readFileSync(resolve(root, "docs/LSS/engine/lss.wasm"));
const reader = resolve(root, "docs/LSS/electric-field.js");
const wasmHash = "2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916";
assert.equal(digest(wasm), wasmHash);
assert.equal(digest(read(reader)), source.reader_sha256);
const kernel = (await WebAssembly.instantiate(wasm)).instance.exports;
const {ElectricField, materialTerms, rational} = await import(pathToFileURL(reader).href);
const path = [1557806171,1557806168,1557806884,1557806904,1557806856,1557806859,1557806857,1557806150,
  1557806151,1557806149,1557806194,1557806206,1557806201,1557806203,1557806200,1557806152];
const left = path.slice(0,8), right = path.slice(8).reverse();
const [a,b] = [left[7],right[7]];
const ends = new Set(path);
const graph = new Map(camera.sites.map(([x]) => [x, []]));
for (const [x,y] of camera.gateways) {
  graph.get(x).push(y);
  graph.get(y).push(x);
}
for (const adj of graph.values()) adj.sort((x,y) => x-y);
const bookings = path.slice(1).map((y,i) => {
  const x = path[i];
  const row = camera.gateways.find(([u,v]) => u===Math.min(x,y) && v===Math.max(x,y));
  assert.ok(row && row[2] !== null);
  return row;
});
assert.deepEqual(bookings[7].slice(0,5), [a,b,49,24,18]);
const exits = path.map(x => graph.get(x).find(y => !ends.has(y)));
assert.ok(exits.every(x => x !== undefined));
const exterior = [exits[0]], parent = new Map([[exits[0],null]]);
for (let i=0; i<exterior.length; ++i) {
  for (const y of graph.get(exterior[i])) if (!ends.has(y) && !parent.has(y)) {
    parent.set(y, exterior[i]);
    exterior.push(y);
  }
}
assert.ok(exits.every(x => parent.has(x)));
const colors = exterior.slice(0,24);
const twice = f => {
  assert.equal(2n*f.n % f.d, 0n);
  return Number(2n*f.n / f.d);
};
function prepare() {
  const field = new ElectricField(camera.gateways.map(row => row.slice(0,2)));
  const stocks = new Map(camera.sites.map(([x]) => [BigInt(x),0]));
  const put = (x,y,f2) => field.write(x,y,rational(f2,2));
  for (const x of colors) stocks.set(BigInt(x), 1);
  // One fixed outward -3/2-third backing seam per active site. Close the
  // exterior on 24 positive thirds using a tree and park all its exchanges.
  const need = new Map(exterior.map(x => [x,colors.includes(x) ? 2 : 0]));
  for (const [i,x] of path.entries()) {
    put(x,exits[i],-3);
    need.set(exits[i],need.get(exits[i])-3);
    stocks.set(BigInt(x),i%2 === 1 ? 5 : 4);
  }
  for (const x of exterior.slice(1).reverse()) {
    const y = parent.get(x);
    put(x,y,need.get(x));
    need.set(y,need.get(y)+need.get(x));
  }
  assert.equal(need.get(exterior[0]),0);
  let excess = 0;
  for (const [i,x] of path.entries()) {
    excess += stocks.get(BigInt(x)) === 5 ? -3 : 3;
    if (i<15) put(x,path[i+1],excess);
  }
  assert.equal(excess,0);
  // Undo the intended lower/upper repair outcome in the input preparation.
  stocks.set(BigInt(a),0);
  stocks.set(BigInt(b),6);
  put(a,b,twice(field.read(a,b))+6);
  return {field,stocks};
}
function gauss({field,stocks}) {
  const sums = new Map(camera.sites.map(([x]) => [x,0]));
  for (const [x,y] of camera.gateways) {
    const f = twice(field.read(x,y));
    assert.equal(f + twice(field.read(y,x)),0);
    sums.set(x,sums.get(x)+f);
    sums.set(y,sums.get(y)-f);
  }
  for (const [x,n] of sums) assert.equal(n,2*kernel.electric_charge_thirds(stocks.get(BigInt(x))));
}
function book({field,stocks},op,x,y,branch=0) {
  const r = field.compare(kernel,op,stocks,x,y,branch);
  assert.equal(twice(r.peer)+twice(r.outward),0);
  return r;
}
const birth = materialTerms(kernel,"repair",0,6);
const branch = birth.findIndex(t => t.left === 5 && t.right === 4);
assert.ok(branch >= 0);
const lowerWeight = stock => Number(stock===5 || stock===6);
// A lower inside the incoming double counts, including every refused source arm.
for (const op of ["exchange","repair","withhold"]) for (let x=0;x<7;x++) for (let y=0;y<7;y++)
  for (const t of materialTerms(kernel,op,x,y))
    assert.equal(lowerWeight(x)+lowerWeight(y),lowerWeight(t.left)+lowerWeight(t.right));
function explore(state, owners) {
  const rows = new Map();
  function visit() {
    const mask = owners.reduce((n,x,i) => n + (state.stocks.get(BigInt(x))===5 ? 2**i : 0),0);
    const flux = owners.slice(1).map((y,i) => {
      const x = owners[i];
      const f = twice(state.field.read(x,y));
      assert.equal(f+twice(state.field.read(y,x)),0);
      return f;
    });
    // A second path to the same placement must reproduce the whole dressing.
    // The projected chamber would omit a state if the seam counters differed.
    if (rows.has(mask)) {
      assert.deepEqual(flux, rows.get(mask)[1]);
      return;
    }
    const moves = [];
    rows.set(mask,[mask,flux,moves]);
    for (let j=0;j<owners.length-1;j++) {
      const [x,y] = owners.slice(j,j+2);
      const r = book(state,"exchange",x,y);
      const dest = mask ^ (r.before[0]===r.before[1] ? 0 : 3<<j);
      assert.deepEqual([r.term.left,r.term.right,r.term.amplitudeHalves],[r.before[1],r.before[0],2]);
      moves.push(dest);
      visit();
      const undone = book(state,"exchange",x,y);
      assert.deepEqual(undone.outward,r.prior);
    }
  }
  visit();
  return [...rows.values()].sort((x,y) => x[0]-y[0]);
}
const bridgeColumns = [];
for (const x of [4,5]) for (const y of [4,5]) {
  const field = new ElectricField([[a,b]]);
  const stocks = new Map([[BigInt(a),x],[BigInt(b),y]]);
  const forward = book({field,stocks},"exchange",a,b);
  const reverse = book({field,stocks},"exchange",a,b);
  assert.deepEqual([forward.term.left,forward.term.right,forward.term.amplitudeHalves],[y,x,2]);
  assert.deepEqual(reverse.outward, rational(0));
  const lead = kernel.electric_charge_thirds(y)-kernel.electric_charge_thirds(x);
  assert.equal(lead,forward.term.changeThirds);
  bridgeColumns.push({input:[x,y],output:[y,x],amplitude_halves:forward.term.amplitudeHalves,change_thirds:lead});
}
const banks = [];
for (const transfer of [0,1,-1]) {
  const state = prepare();
  gauss(state);
  const event = book(state,"repair",a,b,branch);
  assert.deepEqual([twice(event.prior),event.term.changeThirds,twice(event.outward)],[6,-3,0]);
  if (transfer < 0) {
    book(state,"exchange",left[6],a);
    book(state,"exchange",right[6],b);
  }
  if (transfer) book(state,"exchange",a,b);
  gauss(state);
  const masks = [];
  for (const owners of [left,right]) {
    const tableReading = group => {
      const launch = group.reduce((word,x,i) => word + (state.stocks.get(BigInt(x)) === 5 ? 2**i : 0),0);
      const table = explore(state,group);
      const n = group.filter(x => state.stocks.get(BigInt(x)) === 5).length;
      const enclosed = twice(state.field.enclosed(group));
      assert.equal(enclosed + 6*n,0);
      return {lowers:n,launch_mask:launch,cut_thirds:enclosed/2,words:table.length,table_sha256:digest(JSON.stringify(table))};
    };
    const full = tableReading(owners);
    assert.equal(full.words,full.lowers===4 ? 70 : 56);
    // Keep the original backing and all unused owners fixed, including
    // the zero-field link at the remote end of each shorter active guide.
    full.parked_outer_bonds = {};
    for (const length of [2,4,6]) {
      assert.equal(twice(state.field.read(owners[7-length],owners[8-length])),0);
      full.parked_outer_bonds[length] = tableReading(owners.slice(-length));
    }
    masks.push(full);
  }
  gauss(state);
  banks.push({transfer,bridge_thirds:twice(state.field.read(a,b))/2,chambers:masks});
}
const receipt = {release:JSON.parse(manifestText).release,run:camera.run,manifest_sha256:camera.manifest_sha256,
  aperture_sha256:cameraHash,wasm_sha256:wasmHash,reader_sha256:source.reader_sha256,
  path,bookings,backing:exits,positive_color_sites:colors,birth_branches:birth,bridge_columns:bridgeColumns,
  selected_branch:branch,initial_bridge_thirds:3,postbirth_bridge_thirds:0,banks};
const target = new URL("native.json",import.meta.url);
if (action==="--write") writeFileSync(target,JSON.stringify(receipt,null,2)+"\n");
else assert.deepEqual(receipt,JSON.parse(read(target)));
console.log("Verified both chamber menus and both transfer directions on the 901-site aperture.");
