// Run from the OPH checkout against an unmodified, content-pinned LDC clone.
// Stdin is the primary registration. Only the simulator and audit see the stock letters.
import assert from 'node:assert/strict';
import {createHash} from 'node:crypto';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';

const spec = JSON.parse(readFileSync(0, 'utf8'));
const folder = join(process.argv[2], 'docs/LSS');
const digest = s => createHash('sha256').update(s).digest('hex');
function source(name, pin) {
  const text = readFileSync(join(folder, name), 'utf8').replaceAll('\r\n', '\n');
  assert.equal(digest(text), pin, name);
  return text;
}
const moduleURL = text => 'data:text/javascript;base64,' + Buffer.from(text).toString('base64');
const kernel = moduleURL(source('v5-kernel.js',
  '721d01a37db42cea1152741f27a328f88c7f370b8e8f1b8473de0b1f08045018'));
const {initialLabel, simulate, charges, loads} = await import(kernel);
// Expose the simulator's single-contact routine. The original module exports
// only two fixed demonstration apparatuses. Keep the evolution code verbatim.
const driver = source('v5-release.js',
  'ea17eda7da716e9a383d2326124a7a6cedfd5a34d06b367a7205f5b6bd11bc68');
const {input, free} = await import(moduleURL(
  driver.replace("'./v5-kernel.js'", JSON.stringify(kernel)) + '\nexport {input, free};\n'));
const world = await import(moduleURL(source('v5-world-model.js',
  'e07d43a9a166736b5a6e81063b9bbf0a3f65643fbb0034357319b4185da3e7b5')));
const sky = JSON.parse(source('data/reciprocal_seam_v5/world/sky.json',
  'a9b08506f0ed122e478d7789222a967d2882ead4f1c52bae5687804de6bcec4e'));
world.validate(sky);
assert.equal(spec.manifest, world.pin);
const keys = spec.names.map(k => spec.base + k);
assert.deepEqual(keys.map((k,i) => initialLabel(spec.initial_loads[i], k, spec.seed, 0)), spec.initial);

function views() {
  const rows = [];
  for (let chart=0; chart<4; chart++) {
    for (const [j,anchor] of sky.anchors.entries()) {
      rows.push(spec.probes.map(([counts,,point]) => {
        const triple = world.position(point, anchor, chart);
        const origin = world.lift(anchor, chart);
        const x = world.recover(triple, counts[j], j, chart).map((z,k) => z+origin[k]);
        assert.deepEqual(x, world.lift(point, chart));
        return triple;
      }));
    }
  }
  return rows;
}

const groups = new Map();
const index = h => spec.names.indexOf(h);
const active = ['path','fork'].map(name => ({
  ...spec[name], name, ids:spec[name].homes.map(index), barriers:spec[name].walls.map(index)
}));
for (let shot=0; shot<=spec.attempts; shot++) {
  const {labels,electric} = simulate(spec.initial, spec.contacts, {seed:spec.seed, shot, keys});
  if (shot===0) {
    // At the guarded homes the supplied past includes every service. The
    // other homes may have further services after their last required one.
    for (const apparatus of active) for (const i of [...apparatus.ids,...apparatus.barriers])
      assert.equal(loads[labels[i]], spec.terminal_loads[i]);
  }
  for (const apparatus of active) {
    const {name,ids,barriers,inside} = apparatus;
    if (ids.some(i => loads[labels[i]] !== 1) || barriers.some(i => loads[labels[i]] !== 2)) continue;
    const word = ids.map(i => labels[i]);
    assert.equal(word.filter(x => charges[x]===-3).length, 1);
    assert.ok(shot>0);
    const fields = inside.map(i => electric[i]);
    const id = JSON.stringify([name,word,fields]);
    if (!groups.has(id)) groups.set(id, {name,word,fields,shots:[]});
    groups.get(id).shots.push(shot);
  }
}

// The free gate includes ALL link phases. Undo its spectator factor before
// each local rotation, then pay the inactive links once for the matched layer.
function phase(terms, omit, sign) {
  return terms.map(term => {
    const angle = sign*term.fields.reduce((s,e,k) => s+(omit.includes(k) ? 0 : e*e),0)/108;
    const [x,y] = term.z, a = Math.cos(angle), b = Math.sin(angle);
    return {...term,z:[a*x-b*y,b*x+a*y]};
  });
}
function layer(terms, edges, set) {
  for (const k of set) terms = free(phase(terms,[k],1),edges[k],k);
  return phase(terms,set,-1);
}

const question = ({word}) => word.findIndex(x => charges[x]===-3);
const weight = ({z:[a,b]}) => a*a+b*b;
function probabilities(terms) {
  const p = Array(terms[0].word.length).fill(0);
  for (const term of terms) p[question(term)] += weight(term);
  assert.ok(Math.abs(1-p.reduce((s,x)=>s+x,0)) < 1e-10);
  return p;
}

function series({name,word,fields}, copied) {
  const {edges,layers} = spec[name];
  let terms = [input(word,fields)];
  const rates = [probabilities(terms)];
  let mark = null;
  for (let j=0; j<24; j++) {
    terms = layer(terms,edges,layers[j%layers.length]);
    const p = probabilities(terms);
    if (copied && mark===null && p.some(x => x>1e-10 && x<1-1e-10)) {
      mark = j+1;
      terms = terms.map(term => ({...term,tape:[question(term)]}));
    }
    rates.push(p);
  }
  return {rates,mark};
}

function monitor(entry, trial) {
  const {word,fields,name,shots} = entry;
  const {edges,layers} = spec[name];
  let terms = [input(word,fields)];
  let answers = String(question(terms[0]));
  for (let j=0; j<48*layers.length; j++) {
    terms = layer(terms,edges,layers[j%layers.length]);
    const p = probabilities(terms);
    // One conditioned negative-position record. Keep the other colours coherent.
    const draw = parseInt(digest(['oph-v5-route',shots[0],trial,j].join('/')).slice(0,13),16);
    let u = (draw+.5)/2**52;
    const k = p.findIndex(x => (u-=x)<0);
    assert.ok(k>=0);
    answers += k;
    terms = terms.filter(t => question(t)===k).map(t => ({...t,z:t.z.map(x=>x/Math.sqrt(p[k]))}));
  }
  return answers;
}

const frames = views();
const probes = [[1,2,-1],[-2,1,1],[1,1,3]];
function impulses({name,word,fields}) {
  const {edges,layers} = spec[name];
  const sweep = history => layers.reduce((v,set) => layer(v,edges,set),history);
  let start = [input(word,fields)];
  for (let j=0; j<8; j++) start = sweep(start);
  const first = question(input(word, fields));
  function pair(profile, copied=false) {
    return [-1,1].map(sign => {
      const prep = start.map(t => {
        const k = question(t), angle = sign*profile[k];
        const [x,y] = t.z, a = Math.cos(angle), b = Math.sin(angle);
        return {...t,tape:copied?[k]:[],z:[a*x-b*y,b*x+a*y]};
      });
      return probabilities(sweep(prep));
    });
  }
  const local = word.map((_,j) => word.map((_,k) => j===k?Math.PI/2:0));
  const gradients = [frames[0],frames[7]].map(points => probes.map(direction => {
    const profile = word.map((_,j) => direction.reduce(
      (s,v,k) => s+v*(points[j][k]-points[first][k])/256,0));
    return pair(profile);
  }));
  return {local:local.map(x => pair(x)),marked:local.map(x => pair(x,true)),gradients};
}

// Choices are fixed before launch. The answer remains recorded in both arms.
function readouts({name,word,fields}) {
  const {edges,layers} = spec[name];
  const prefix = [[input(word,fields)]];
  const step = (u,j) => layer(u,edges,layers[j%layers.length]);
  for (let j=0; j<28; j++) prefix.push(step(prefix[j],j));
  function marked(cut,site,end) {
    let u = prefix[cut].map(t => ({...t,tape:[question(t)===site]}));
    for (let j=cut; j<end; j++) u = step(u,j);
    return probabilities(u);
  }
  const readings = [probabilities(prefix[28]),...spec.marks.map(([t,h])=>marked(t,h,28))];
  const front = [];
  const seen = new Set([question(prefix[0][0])]);
  for (let j=1; j<=8; j++) {
    probabilities(prefix[j]).forEach((p,k) => {
      if (p>1e-10 && !seen.has(k)) {
        seen.add(k);
        front.push([j,k,marked(j,k,j+3)]);
      }
    });
  }
  return {readings,front};
}

const output = [];
for (const entry of groups.values()) {
  const {rates} = series(entry,false);
  const {rates:interrupted,mark} = series(entry,true);
  const histories = Array.from({length:64},(_,i) => monitor(entry,i));
  output.push({...entry,rates,mark,interrupted,histories,impulses:impulses(entry),...readouts(entry)});
}
console.log(JSON.stringify({manifest:world.pin,attempts:spec.attempts,views:frames,probes,
                            marks:spec.marks,output}));
