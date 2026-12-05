// The wiring, stations and ranges that independent_check.py reads, from registered collider code alone.
//
// From the RER root (independent_check.py runs this file and reads what it prints):
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/signal_race/registered_wiring.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// Prints one JSON document. For the complete Level 6 sphere with every gateway enrolled and with the
// registered gateway offers: the enrolled peer of every gateway, the owner and the slot across every gateway,
// the stations of the ruler reader, their first-receipt ranges, and the chain ranges and the chain chart at
// chain lengths 120 and 200. It imports nothing from lib.mjs or race.mjs.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const LSS = join(resolve(process.argv[2] || join(RER, '..', 'large-defect-collider')), 'docs/LSS');
const R = await import(pathToFileURL(join(LSS, 'record-rulers.js')).href), W = await import(pathToFileURL(join(LSS, 'whole-sphere.js')).href);
const sha = name => createHash('sha256').update(readFileSync(join(LSS, name))).digest('hex');
const out = {digests: Object.fromEntries(['record-rulers.js', 'whole-sphere.js', 'native-preparation.js', 'causal-set.js', 'sphere-geometry.js', 'sphere-frame.js'].map(name => [name, sha(name)])), seed: null, preparations: {}};
for (const complete of [true, false]) {
  const model = R.rulerSphere({level: 6, complete}), n = model.owners;
  const back = new Array(3 * n), across = new Array(3 * n);
  for (let i = 0; i < n; i++) for (let s = 0; s < 3; s++) { const [p, r] = W.portAt(6, BigInt(i), s); across[3 * i + s] = Number(p); back[3 * i + s] = r; }
  const stations = R.chooseStations(model, {reach: 25, count: 25, apart: 6, draw: 0}), m = stations.length;
  const first = Array.from(R.firstReceiptRanges(model, stations));
  const chains = {};
  for (const T of [120, 200]) {
    const read = R.readChains(model, stations, {versions: T, reach: 25}), sq = R.chainRangesSquared(read.logWeight, m), chart = R.flatChart(sq, m);
    chains[T] = {range: Array.from(sq, Math.sqrt), x: Array.from(chart.coordinates[0]), y: Array.from(chart.coordinates[1])};
  }
  out.seed = String(model.seed);
  out.preparations[complete ? 'every_gateway_enrolled' : 'registered_enrollment'] = {owners: n, peers: Array.from(model.peers), across, back, stations, first, chains};
}
process.stdout.write(JSON.stringify(out));
