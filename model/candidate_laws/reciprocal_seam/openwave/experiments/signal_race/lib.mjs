// Shared pieces of the signal race (row 21, link 7). Imported by race.mjs and exact_check.mjs, which run
// from the RER root. The collider checkout is the folder large-defect-collider beside the RER checkout, or
// the first argument of the script.
//
// Registered code that is used as it is (Large Defect Collider, docs/LSS):
//   record-rulers.js      rulerSphere, gatewaysFrom, chooseStations, firstReceiptRanges, readChains,
//                         chainRangesSquared, flatChart, bearingHarmonics, screenLayout
//   whole-sphere.js       portAt (the peer and the peer's slot across a gateway of the complete sphere)
//   native-preparation.js enrolledSphere (gateway offers from the registered seed)
//   causal-set.js         wiringFromPorts, causalSet (the journal order under all consultations)
//   electric-field.js     ElectricField, rational, materialTerms (exact seam field and booked exchange)
//   engine/lss.wasm       the compiled native kernel (exchange terms)
// Own code of this experiment, each piece checked against the registered code in exact_check.mjs:
//   traceRings, ringChart, walkChart   face charts, both declarations of this test
//   FloatField                         the face step on typed arrays
//   IntegerField                       the face step in whole numbers
//   narrowband                         the reflector's narrowband reading of its own seam record
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

export const RELEASE = '20261203-electric-seams-v1';
export const MANIFEST_SHA256 = 'dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a';
export const NONE = -1;
export const DRAWS = 2000;                       // draws of random bearings behind each 95th percentile
export const sha = bytes => createHash('sha256').update(bytes).digest('hex');
export const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));

export async function loadCollider(argument) {
  const root = resolve(argument || join(RER, '..', 'large-defect-collider'));
  const LSS = join(root, 'docs/LSS');
  const names = ['record-rulers.js', 'whole-sphere.js', 'native-preparation.js', 'causal-set.js', 'electric-field.js',
    'sphere-geometry.js', 'sphere-frame.js', 'engine/lss.wasm'];
  const digests = Object.fromEntries(names.map(name => [name, sha(readFileSync(join(LSS, name)))]));
  const load = name => import(pathToFileURL(join(LSS, name)).href);
  const [rulers, sphere, preparation, causal, electric] = await Promise.all(names.slice(0, 5).map(load));
  const kernel = (await WebAssembly.instantiate(readFileSync(join(LSS, 'engine/lss.wasm')))).instance.exports;
  if (kernel.electric_abi_version() !== 1) throw Error('Collider engine version mismatch.');
  const manifest = sha(readFileSync(join(RER, 'model/candidate_laws/reciprocal_seam/runs/manifest.json')));
  if (manifest !== MANIFEST_SHA256) throw Error('The run manifest of the release differs from its digest.');
  return {digests, rulers, sphere, preparation, causal, electric, kernel};
}

// The gateways of a ruler model with the peer's slot of every gateway. `peers[3 i + s]` is the enrolled peer
// of owner i across slot s or NONE; `back[3 i + s]` the slot of that gateway at the peer, from the geometry
// of the complete sphere, also for a gateway that is not enrolled; `across[3 i + s]` the owner across it.
export function gateways(collider, model) {
  const {level, owners: n, peers} = model, back = new Int8Array(3 * n), across = new Int32Array(3 * n);
  for (let i = 0; i < n; i++) for (let s = 0; s < 3; s++) {
    const [peer, slot] = collider.sphere.portAt(level, BigInt(i), s);
    across[3 * i + s] = Number(peer); back[3 * i + s] = slot;
    if (peers[3 * i + s] !== NONE && peers[3 * i + s] !== Number(peer)) throw Error('The model and the sphere disagree on a gateway.');
  }
  return {level, owners: n, peers, back, across};
}

// Seams: one per enrolled gateway pair, numbered in the order of (lower owner, its slot). The sign of a
// traversal a -> b is +1 when a < b, the convention of ElectricField.
export function seamTable(g) {
  const {owners: n, peers} = g, seamOf = new Int32Array(3 * n).fill(NONE), ends = [];
  for (let i = 0; i < n; i++) for (let s = 0; s < 3; s++) {
    const j = peers[3 * i + s];
    if (j === NONE || j < i) continue;
    const id = ends.length / 2; ends.push(i, j);
    seamOf[3 * i + s] = id; seamOf[3 * j + g.back[3 * i + s]] = id;
  }
  return {count: ends.length / 2, ends: Int32Array.from(ends), seamOf};
}

// The rings of the complete sphere, by the tracer of the row 29 record (finite_pulse.enrolled_faces): leave
// owner a through slot s, arrive at the peer's slot r, leave through slot (r + 1) mod 3. Each ring has five
// or six owners. A ring is returned as its darts 3 a + s.
export function traceRings(g) {
  const {owners: n, across, back} = g, seen = new Uint8Array(3 * n), rings = [];
  for (let start = 0; start < 3 * n; start++) {
    if (seen[start]) continue;
    const ring = [];
    for (let dart = start; !seen[dart];) {
      seen[dart] = 1; ring.push(dart);
      const a = Math.floor(dart / 3), s = dart % 3;
      dart = 3 * across[3 * a + s] + (back[3 * a + s] + 1) % 3;
    }
    if (ring.length !== 5 && ring.length !== 6) throw Error('A ring of ' + ring.length + ' owners.');
    rings.push(ring);
  }
  return rings;
}

const chartFrom = (g, seams, walks, name) => {
  // A face is a closed walk of darts. Its boundary chain gives each seam the sum of the signs of its
  // traversals: a seam walked once has +1 or -1, a seam walked in both directions has 0 and drops out.
  const start = [0], seam = [], sign = [], faceOfDart = new Int32Array(3 * g.owners).fill(NONE), lengths = [];
  let twice = 0, withTwice = 0, empty = 0, repeating = 0;
  walks.forEach((walk, f) => {
    const sum = new Map();
    for (const dart of walk) {
      const a = Math.floor(dart / 3), b = g.peers[dart];
      if (b === NONE) throw Error('A face walks a gateway that is not enrolled.');
      faceOfDart[dart] = f;
      const id = seams.seamOf[dart];
      sum.set(id, (sum.get(id) ?? 0) + (a < b ? 1 : -1));
    }
    let own = 0, dropped = 0;
    for (const [id, value] of sum) {
      if (value === 0) { dropped++; continue; }
      if (value !== 1 && value !== -1) throw Error('A seam is walked twice in one direction.');
      seam.push(id); sign.push(value); own++;
    }
    twice += dropped; if (dropped) withTwice++; if (!own) empty++;
    if (new Set(walk.map(dart => Math.floor(dart / 3))).size !== walk.length) repeating++;
    start.push(seam.length); lengths.push(walk.length);
  });
  return {name, faces: walks.length, walks, start: Int32Array.from(start), seam: Int32Array.from(seam), sign: Int8Array.from(sign),
    faceOfDart, walkLengths: lengths, seamsWalkedTwice: twice, facesWithASeamWalkedTwice: withTwice, facesWithNoBoundary: empty,
    facesWhoseWalkRepeatsAnOwner: repeating};
};

// Ring chart, a declaration: every ring of five or six owners whose seams are all enrolled is one oriented
// face. This is the rule of the row 29 tracer (finite_pulse.enrolled_faces). The specification leaves the
// chart and the step of the free field evolution to the declared preparation.
export function ringChart(g, seams, rings = traceRings(g)) {
  const intact = rings.filter(ring => ring.every(dart => g.peers[dart] !== NONE));
  return Object.assign(chartFrom(g, seams, intact, 'ring'), {rings: rings.length});
}

// Walk chart, a declaration of this experiment outside the research record: every face of the enrolled graph
// as it lies on the sphere, with its whole boundary walk. Leave owner a through an enrolled slot s, arrive at
// the peer's slot r, and leave through the next enrolled slot after r in the order r + 1, r + 2, r. Each orbit
// of that rule is one face. Where neither other slot is enrolled the walk turns round and uses the seam a
// second time. A walk that passes an owner twice is no simple cycle: the registered ElectricField refuses it.
export function walkChart(g, seams) {
  const {owners: n, peers, back} = g, seen = new Uint8Array(3 * n), walks = [];
  const next = dart => {
    const a = Math.floor(dart / 3), s = dart % 3, b = peers[dart], r = back[3 * a + s];
    for (let k = 1; k <= 3; k++) { const t = (r + k) % 3; if (peers[3 * b + t] !== NONE) return 3 * b + t; }
    throw Error('An enrolled gateway with no enrolled return.');
  };
  for (let start = 0; start < 3 * n; start++) {
    if (seen[start] || peers[start] === NONE) continue;
    const walk = [];
    for (let dart = start; !seen[dart]; dart = next(dart)) { seen[dart] = 1; walk.push(dart); }
    walks.push(walk);
  }
  return chartFrom(g, seams, walks, 'walk');
}

// The face step on typed arrays: faces first, then seams, the order of ElectricField.step. `weight` reads
// one seam at another weight into the circulation of its faces (the planted anisotropy); `curl` false leaves
// the face kick out.
export class FloatField {
  constructor(seams, chart, {h = 1 / 3, weight = null, curl = true} = {}) {
    this.seams = seams; this.chart = chart; this.h = h; this.weight = weight; this.curl = curl;
    this.E = new Float64Array(seams.count); this.B = new Float64Array(chart.faces);
  }
  reset() { this.E.fill(0); this.B.fill(0); }
  // One unit of e, three thirds, around face f along its walk.
  launch(f, thirds = 3) {
    const {start, seam, sign} = this.chart;
    for (let q = start[f]; q < start[f + 1]; q++) this.E[seam[q]] += sign[q] * thirds;
  }
  step() {
    const {start, seam, sign, faces} = this.chart, {E, B, h, weight} = this;
    if (this.curl) for (let f = 0; f < faces; f++) {
      let circulation = 0;
      if (weight) for (let q = start[f]; q < start[f + 1]; q++) circulation += sign[q] * weight[seam[q]] * E[seam[q]];
      else for (let q = start[f]; q < start[f + 1]; q++) circulation += sign[q] * E[seam[q]];
      B[f] -= h * circulation;
    }
    for (let f = 0; f < faces; f++) {
      const shift = h * B[f];
      if (shift !== 0) for (let q = start[f]; q < start[f + 1]; q++) E[seam[q]] += sign[q] * shift;
    }
  }
}

// The same step in whole numbers, for the first nonzero reading. With h = 1/p and readings in thirds of e,
// E_n = e_n / p^(2n) and B_n = b_n / p^(2n-1): b' = p^2 b - C^T e, then e' = p^2 e + C b'. Only seams and
// faces that hold a nonzero number are stored, so a run of a few dozen steps from one launch is small.
export class IntegerField {
  constructor(seams, chart, {p = 3} = {}) {
    this.seams = seams; this.chart = chart; this.e = new Map(); this.b = new Map(); this.n = 0; this.pp = BigInt(p * p);
    if (!chart.facesOfSeam) {
      const of = Array.from({length: seams.count}, () => []);
      for (let f = 0; f < chart.faces; f++) for (let q = chart.start[f]; q < chart.start[f + 1]; q++) of[chart.seam[q]].push(f);
      chart.facesOfSeam = of;
    }
  }
  launch(f, thirds = 3n) {
    const {start, seam, sign} = this.chart;
    for (let q = start[f]; q < start[f + 1]; q++) this.e.set(seam[q], (this.e.get(seam[q]) ?? 0n) + BigInt(sign[q]) * thirds);
  }
  step() {
    const {start, seam, sign, facesOfSeam} = this.chart, {e, b, pp} = this, touched = new Set(b.keys());
    for (const [id, value] of e) if (value !== 0n) for (const f of facesOfSeam[id]) touched.add(f);
    for (const f of touched) {
      let circulation = 0n;
      for (let q = start[f]; q < start[f + 1]; q++) { const value = e.get(seam[q]); if (value) circulation += BigInt(sign[q]) * value; }
      const value = pp * (b.get(f) ?? 0n) - circulation;
      if (value === 0n) b.delete(f); else b.set(f, value);
    }
    for (const [id, value] of e) e.set(id, pp * value);
    for (const [f, value] of b) for (let q = start[f]; q < start[f + 1]; q++) e.set(seam[q], (e.get(seam[q]) ?? 0n) + BigInt(sign[q]) * value);
    this.n++;
  }
  nonzero(id) { const value = this.e.get(id); return value !== undefined && value !== 0n; }
}

// The faces that pass an owner: the faces of the darts that leave it through its enrolled gateways, each
// once, without the faces that have no boundary. An owner launches one unit of e around each of them, which
// centres the launch on the owner whose records give the ranges: with three rings the readings on the owner's
// own three seams cancel and the launch is a unit circulation around the twelve seams that enclose the rings.
export function facesThrough(chart, owner) {
  const faces = [];
  for (let s = 0; s < 3; s++) {
    const f = chart.faceOfDart[3 * owner + s];
    if (f !== NONE && chart.start[f + 1] > chart.start[f] && !faces.includes(f)) faces.push(f);
  }
  return faces;
}

// Narrowband reading of one owner's seam record. `series[s]` is the record of gateway slot s, one sample per
// own committed record, as launched minus parked. a_s(t) = sum_n w_s(n) exp(-(n-t)^2 / 2 sigma^2) exp(-i omega n),
// envelope I(t) = sum_s |a_s(t)|^2. Reception is the t of the greatest I, refined by the parabola through
// ln I at the three records around it. The phase is half the argument of sum_s a_s(t)^2 at the record of the
// greatest I: the three seams of an owner read one wave with signs that depend on its bearing, and the sum
// of squares removes them. `phaseDelay` is the delay nearest the reception among -phase/omega + m pi/omega.
export function narrowband(series, {omega, sigma}) {
  const N = series[0].length, reach = Math.ceil(5 * sigma), envelope = new Float64Array(N), re2 = new Float64Array(N), im2 = new Float64Array(N);
  for (let t = 0; t < N; t++) {
    let total = 0, p = 0, q = 0;
    for (const w of series) {
      let re = 0, im = 0;
      for (let n = Math.max(0, t - reach); n <= Math.min(N - 1, t + reach); n++) {
        if (w[n] === 0) continue;
        const g = Math.exp(-((n - t) ** 2) / (2 * sigma * sigma));
        re += w[n] * g * Math.cos(omega * n); im -= w[n] * g * Math.sin(omega * n);
      }
      total += re * re + im * im; p += re * re - im * im; q += 2 * re * im;
    }
    envelope[t] = total; re2[t] = p; im2[t] = q;
  }
  let peak = 0;
  for (let t = 1; t < N; t++) if (envelope[t] > envelope[peak]) peak = t;
  if (!(envelope[peak] > 0)) return {reached: false};
  // The window of the run has to hold the record after the peak.
  if (peak === 0 || peak === N - 1 || !(envelope[peak - 1] > 0) || !(envelope[peak + 1] > 0)) return {reached: true, atTheEdge: true, peakRecord: peak};
  const refine = t => { const a = Math.log(envelope[t - 1]), b = Math.log(envelope[t]), c = Math.log(envelope[t + 1]); return t + (a - c) / (2 * (a - 2 * b + c)); };
  const group = refine(peak);
  // Phase of the carrier at the peak record, as a delay modulo half a period.
  const phase = Math.atan2(im2[peak], re2[peak]) / 2, half = Math.PI / omega;
  let delay = -phase / omega;
  delay += half * Math.round((group - delay) / half);
  return {reached: true, group, phaseDelay: delay, peakRecord: peak, peakEnvelope: Math.sqrt(envelope[peak])};
}

// Harmonics of a list of [bearing, value] rows about the mean of the values, as bearingHarmonics of the ruler
// reader computes them for pairs: amplitude relative to the mean, crest, and the 95th percentile of the
// amplitude when the same values are given bearings drawn at random. `relative` false takes the values as
// residuals that are relative.
export function harmonics(rows, {orders = [2, 4, 6], resamples = DRAWS, seed = 99, relative = true} = {}) {
  let mean = 0; for (const row of rows) mean += row[1]; mean /= rows.length;
  const value = row => relative ? row[1] / mean - 1 : row[1];
  const parts = (order, bearing) => {
    let c = 0, s = 0;
    for (const row of rows) { const t = bearing(row); c += value(row) * Math.cos(order * t); s += value(row) * Math.sin(order * t); }
    return [2 * c / rows.length, 2 * s / rows.length];
  };
  return orders.map(order => {
    let state = seed + 7919 * order >>> 0;
    const next = () => (state = Math.imul(state ^ state >>> 15, 2246822519) + 0x9e3779b9 | 0, (state >>> 0) / 2 ** 32);
    const chance = Array.from({length: resamples}, () => { const [c, s] = parts(order, () => 2 * Math.PI * next()); return Math.hypot(c, s); }).sort((p, q) => p - q);
    const [c, s] = parts(order, row => row[0]), turn = 360 / order;
    return {order, amplitude: Math.hypot(c, s), crest_degrees: ((Math.atan2(s, c) * 180 / Math.PI / order) % turn + turn) % turn, random_bearings_95th_percentile: chance[Math.ceil(.95 * resamples) - 1]};
  });
}

// Least squares of y on x with an intercept. Misfits are relative to the fit.
export function fit(x, y) {
  const n = x.length;
  let sxx = 0, sxy = 0, sx = 0, sy = 0;
  for (let i = 0; i < n; i++) { sxx += x[i] * x[i]; sxy += x[i] * y[i]; sx += x[i]; sy += y[i]; }
  const slope = (n * sxy - sx * sy) / (n * sxx - sx * sx), intercept = (sy - slope * sx) / n;
  const misfit = x.map((v, i) => y[i] / (intercept + slope * v) - 1);
  let sum = 0, worst = 0;
  for (const m of misfit) { sum += Math.abs(m); if (Math.abs(m) > worst) worst = Math.abs(m); }
  return {slope, intercept, misfit, mean: sum / n, worst};
}

export const round = (x, digits = 6) => Number.isFinite(x) ? Number(x.toPrecision(digits)) : x;

// A result file: objects indented by one space; a list of numbers and strings, or a small object of such
// values, on one line; a list of lists one row per line.
export function compact(value, indent = '') {
  const plain = v => v === null || typeof v !== 'object', list = v => Array.isArray(v) && v.every(plain);
  const flat = v => plain(v) || list(v) || (!Array.isArray(v) && Object.values(v).every(x => x === undefined || plain(x) || list(x)) && JSON.stringify(v).length <= 150);
  if (flat(value)) return JSON.stringify(value);
  const inner = indent + ' ';
  if (Array.isArray(value)) return '[\n' + value.map(v => inner + compact(v, inner)).join(',\n') + '\n' + indent + ']';
  return '{\n' + Object.entries(value).filter(([, v]) => v !== undefined).map(([k, v]) => inner + JSON.stringify(k) + ': ' + compact(v, inner)).join(',\n') + '\n' + indent + '}';
}
