// Run the collider's released pair instrument, its pointer and two changed range programs.
import {createHash} from 'node:crypto';
import {readFile} from 'node:fs/promises';
import {resolve, join} from 'node:path';

if (process.argv.length !== 3) throw Error('Usage: node acquire.mjs COLLIDER_CHECKOUT');
const lab = resolve(process.argv[2], 'docs/LSS');
const sha = bytes => createHash('sha256').update(bytes).digest('hex');
async function file(name, expected) {
  const raw = await readFile(join(lab, name));
  const bytes = name.endsWith('.wasm') ? raw : Buffer.from(raw.toString('utf8').replaceAll('\r\n', '\n'));
  if (sha(bytes) !== expected) throw Error('Different collider asset: ' + name);
  return bytes;
}
const registry = JSON.parse(await file('data/volume-pair.json',
  '560390f40e6dbbb16ceac0085bb09b9159c4a8931b024758dafdcb2f56b6416e'));
const h = registry.inputs;
const [apertures, targets, routes] = await Promise.all([
  ['data/volume-apertures.json', h.aperture], ['data/volume-marker-native.json', h.target],
  ['data/volume-pair-routes.json', h.routes],
].map(async ([name, hash]) => JSON.parse(await file(name, hash)).boards));
const wasm = (await WebAssembly.instantiate(await file('engine/aperture-pointer.wasm', h.kernel))).instance.exports;
const baseName = 'campaign-volume-engine.js', coreName = 'campaign-volume-pair-core.js';
const moduleURL = bytes => 'data:text/javascript;base64,' + Buffer.from(bytes).toString('base64');
const baseURL = moduleURL(await file(baseName, h.original));
const original = (await file(coreName, h.reader)).toString();
const {mount} = await import(baseURL);
const boards = Object.fromEntries(Object.entries(apertures).map(([name, data]) => [name, mount(name, data)]));
const released = '[2.25,2.85,5,2.85,2.25][epoch]+(epoch===2?0:.04*Math.sin(variant))';
const drives = {
  released,
  affine: '5-Math.abs(epoch-2)*(1.36+.02*Math.sin(variant))',
  quadratic: '5-(epoch-2)**2*(.68+.01*Math.sin(variant))',
};
const trials = {}, routeBooks = {}, relabeling = {};
const swapSite = '      const rows=meters.map((meter,i)=>{';
if (original.split(swapSite).length !== 2) throw Error('Pair source preparation changed');
const reassign = `      [sources[0].range, sources[1].range] = [sources[1].range, sources[0].range];
      [sources[0].direction, sources[1].direction] = [sources[1].direction, sources[0].direction];
`;
async function player(code) {
  const resolved = code.replace("'./campaign-volume-engine.js'", JSON.stringify(baseURL));
  return (await import(moduleURL(resolved))).pairTrial;
}
const relabeled = await player(original.replace(swapSite, reassign + swapSite));
const radial = ['R1', 'R2', 'R3', 'R4', 'R5'];
function blocks(rec) {
  const counts = rec.streams.map(s => s.count);
  if (rec.shots !== 262144 || counts.length !== 4 || counts.reduce((x,y) => x+y) !== rec.count)
    throw Error('Incomplete pointer record');
  return counts;
}
for (const [drive, expression] of Object.entries(drives)) {
  if (original.split(released).length !== 2) throw Error('Range drive is not unique');
  let code = original.replace(released, expression);
  if (drive === 'quadratic') {
    // Keep each physical head on its branch as it turns at the shared depth.
    const side = 'sense=epoch>2?-1:1';
    if (code.split(side).length !== 2) throw Error('Range assignment changed');
    code = code.replace(side, 'sense=1');
  }
  const pairTrial = await player(code);
  trials[drive] = [];
  for (const {board, variant} of registry.cases) {
    const r = pairTrial(boards[board], targets[board], routes[board], variant, wasm);
    if (drive === 'released') {
      const swapped = relabeled(boards[board], targets[board], routes[board], variant, wasm);
      const hasher = createHash('sha256');
      for (const [k, f] of r.frames.entries()) for (const [a, arm] of f.arms.entries()) {
        const other = swapped.frames[k].arms[a];
        for (const [j, s] of arm.sources.entries()) {
          if (s.station !== other.sources[j].station || s.range !== other.sources[1-j].range ||
              JSON.stringify(s.direction) !== JSON.stringify(other.sources[1-j].direction))
            throw Error('Source heads did not exchange their guide settings');
        }
        const records = JSON.stringify(arm.records);
        if (JSON.stringify(other.records) !== records) throw Error('Relabeled head was visible');
        hasher.update(records);
      }
      relabeling[board + '-' + variant] = hasher.digest('hex');
    }
    const lamp = radial.map(id => [blocks(r.calibrations[id].minus), blocks(r.calibrations[id].plus)]);
    const frames = r.frames.map(({arms, trigger, end, epoch}) => {
      const read = arm => radial.map(id => arm.records.find(v => v.id === id));
      const records = read(arms[0]);
      if (JSON.stringify(records) !== JSON.stringify(read(arms[1])))
        throw Error('Swapping bearings changed a radial word');
      const readTiming = arm => arm.records.map(({id, station, trigger, arrival, ingress, paths, relay}) =>
        ({id, station, trigger, arrival, ingress, paths, relay}));
      const timing = readTiming(arms[0]);
      const key = JSON.stringify(timing);
      if (JSON.stringify(readTiming(arms[1])) !== key) throw Error('Swapped bearing changed the appointments');
      routeBooks[board] ??= {launch: r.launchOffsets, trigger, end, rows: timing};
      if (JSON.stringify(routeBooks[board].rows) !== key || routeBooks[board].end !== end ||
          JSON.stringify(r.launchOffsets) !== JSON.stringify(routeBooks[board].launch))
        throw Error('Changed native arrivals, stations or relay routes');
      const {near, far} = arms[0].fit;
      return {counts: records.map(blocks), inputRanges: arms.map(arm => arm.sources.map(s => s.range)),
              near: [near.value, ...near.bounds],
              far: [far.value, ...far.bounds], epoch};
    });
    trials[drive].push({board, variant, lamp, frames});
  }
}
console.log(JSON.stringify({pin: 'a08d3f44a9f9a5b7c048dfb73780d8423566e2f6',
                            registry: h, blocks: 4, shots_per_block: 65536, routeBooks, relabeling, trials}));
