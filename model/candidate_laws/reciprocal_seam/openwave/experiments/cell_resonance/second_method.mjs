// Second method for B's battery scan and O's click record (row 03, resonance on one cell).
//
// From the RER root:
//   node model/candidate_laws/reciprocal_seam/openwave/experiments/cell_resonance/second_method.mjs [COLLIDER]
// COLLIDER is the collider checkout (default: the folder large-defect-collider beside the RER checkout).
//
// Shares no code with resonance.py: the cell wiring comes from the faces of the Large Defect Collider's
// icosahedron, the generator is written from the seam formula of the specification, the propagation uses an
// own Jacobi diagonalisation, and line centres come from a golden-section search. The registered seams of
// carrier.py and the registered contrast weight of replay.py are read as text.
// Writes second-method.json beside this file.
import {createHash} from 'node:crypto';
import {readFileSync, writeFileSync} from 'node:fs';
import {dirname, join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';

const HERE = dirname(fileURLToPath(import.meta.url));
const RER = process.env.RER_ROOT || fileURLToPath(new URL('../../../../../../', import.meta.url));
const COLLIDER = resolve(process.argv[2] || join(RER, '..', 'large-defect-collider'));
const LSS = join(COLLIDER, 'docs/LSS');
const {icosahedron} = await import(pathToFileURL(join(LSS, 'sphere-geometry.js')).href);
const sha = path => createHash('sha256').update(readFileSync(path)).digest('hex');

// wiring: the seams are the edges of the twenty faces
const seamKeys = new Set();
for (const face of icosahedron.faces)
  for (let i = 0; i < 3; i++) {
    const a = face[i], b = face[(i + 1) % 3];
    seamKeys.add(Math.min(a, b) + ',' + Math.max(a, b));
  }
const seams = [...seamKeys].map(k => k.split(',').map(Number));
const carrier = readFileSync(join(RER, 'model/executable_model/carrier.py'), 'utf8');
const registered = new Set([...carrier.match(/CELL_SEAMS = \(([\s\S]*?)\n\)/)[1].matchAll(/\((\d+), (\d+)\)/g)]
  .map(m => m[1] + ',' + m[2]));
const sameWiring = registered.size === seamKeys.size && [...seamKeys].every(k => registered.has(k));
const kappa = Number(readFileSync(join(RER, 'model/experiments/joined_seam/replay.py'), 'utf8').match(/^KAPPA = (\d+)$/m)[1]);

// generator on the one-load sector: per open seam (I - S)/2 + kappa (n_a - n_b)^2
function cellGenerator(open) {
  const h = Array.from({length: 12}, () => new Float64Array(12));
  for (const [a, b] of open) {
    h[a][a] += kappa + 0.5; h[b][b] += kappa + 0.5; h[a][b] -= 0.5; h[b][a] -= 0.5;
  }
  return h;
}

// cyclic Jacobi for a real symmetric matrix: returns eigenvalues and the orthogonal matrix of eigenvectors
function jacobi(input) {
  const n = input.length, a = input.map(r => Float64Array.from(r));
  const v = Array.from({length: n}, (_, i) => { const r = new Float64Array(n); r[i] = 1; return r; });
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) off += a[p][q] * a[p][q];
    if (off < 1e-28) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(a[p][q]) < 1e-300) continue;
      const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
      const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) {
        const akp = a[k][p], akq = a[k][q];
        a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq;
      }
      for (let k = 0; k < n; k++) {
        const apk = a[p][k], aqk = a[q][k];
        a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk;
      }
      for (let k = 0; k < n; k++) {
        const vkp = v[k][p], vkq = v[k][q];
        v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq;
      }
    }
  }
  return {values: a.map((r, i) => r[i]), vectors: v};
}

// probability of each basis outcome after exposure t from a real start vector
function outcome(matrix, start, t) {
  const {values, vectors} = jacobi(matrix), n = matrix.length;
  const coefficient = values.map((_, k) => { let s = 0; for (let i = 0; i < n; i++) s += vectors[i][k] * start[i]; return s; });
  const p = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    let re = 0, im = 0;
    for (let k = 0; k < n; k++) {
      re += vectors[i][k] * coefficient[k] * Math.cos(t * values[k]);
      im -= vectors[i][k] * coefficient[k] * Math.sin(t * values[k]);
    }
    p[i] = re * re + im * im;
  }
  return p;
}

const RUNGS = 3, STRENGTH = 1 / 96, EXPOSURE = 48 * Math.PI, PULSE = Math.PI / 6;
function gain(cell, g, strength = STRENGTH, exposure = EXPOSURE) {
  const n = 12 * RUNGS, h = Array.from({length: n}, () => new Float64Array(n));
  for (let a = 0; a < 12; a++) for (let b = 0; b < 12; b++)
    for (let r = 0; r < RUNGS; r++) h[a * RUNGS + r][b * RUNGS + r] += cell[a][b];
  for (let a = 0; a < 12; a++) for (let r = 0; r < RUNGS; r++) h[a * RUNGS + r][a * RUNGS + r] += g * r;
  for (let r = 0; r + 1 < RUNGS; r++) { h[r][r + 1] += strength; h[r + 1][r] += strength; }   // port zero only
  const start = new Float64Array(n); start[0] = 1;                                           // port zero, rung 0
  const p = outcome(h, start, exposure);
  let stay = 0;
  for (let a = 0; a < 12; a++) stay += p[a * RUNGS];
  return 1 - stay;
}

function readBattery(cell) {
  const grid = Array.from({length: 361}, (_, i) => (40 + i) / 100);
  const scan = grid.map(g => gain(cell, g));
  const peaks = [];
  for (let i = 0; i < grid.length; i++) {
    if (scan[i] < 1e-3) continue;
    let top = true;
    for (let j = Math.max(0, i - 3); j <= Math.min(grid.length - 1, i + 3); j++) if (scan[j] > scan[i]) top = false;
    if (top) peaks.push(i);
  }
  const kept = peaks.filter(i => !peaks.some(j => scan[j] > scan[i] && Math.abs(grid[i] - grid[j]) >= 0.04 &&
    scan[i] <= 1.5 * scan[j] * (2 / (Math.abs(grid[i] - grid[j]) * EXPOSURE)) ** 2));
  const lines = kept.map(i => {
    let lo = grid[i] - 0.01, hi = grid[i] + 0.01;
    const ratio = (Math.sqrt(5) - 1) / 2;
    let x1 = hi - ratio * (hi - lo), x2 = lo + ratio * (hi - lo), f1 = gain(cell, x1), f2 = gain(cell, x2);
    while (hi - lo > 1e-10) {
      if (f1 < f2) { lo = x1; x1 = x2; f1 = f2; x2 = lo + ratio * (hi - lo); f2 = gain(cell, x2); }
      else { hi = x2; x2 = x1; f2 = f1; x1 = hi - ratio * (hi - lo); f1 = gain(cell, x1); }
    }
    const centre = (lo + hi) / 2;
    return {grid_line: grid[i], grid_gain: scan[i], refined_centre: centre, refined_gain: gain(cell, centre)};
  });
  return {probability_of_a_gain_at_each_scan_point: scan, lines};
}

function clickRecord(cell) {
  const start = new Float64Array(12); start[0] = 1;
  return Array.from({length: 33}, (_, n) => outcome(cell, start, n * PULSE)[0]);
}

// JSON text: one line for a list that holds no object, for a short object and for a row of plain values
const isObject = v => v !== null && typeof v === 'object' && !Array.isArray(v);
const holdsObject = v => isObject(v) || (Array.isArray(v) && v.some(holdsObject));
const flatText = v => Array.isArray(v) ? '[' + v.map(flatText).join(', ') + ']'
  : isObject(v) ? '{' + Object.entries(v).map(([k, x]) => JSON.stringify(k) + ': ' + flatText(x)).join(', ') + '}'
  : JSON.stringify(v);
function compact(value, indent = 0) {
  const flat = flatText(value);
  const plain = isObject(value) && !Object.values(value).some(v => v !== null && typeof v === 'object');
  if (!holdsObject(value) || flat.length + indent <= (plain ? 360 : 118)) return flat;
  const pad = ' '.repeat(indent + 1);
  const rows = isObject(value)
    ? Object.entries(value).map(([k, v]) => pad + JSON.stringify(k) + ': ' + compact(v, indent + 1))
    : value.map(v => pad + compact(v, indent + 1));
  return (isObject(value) ? '{\n' : '[\n') + rows.join(',\n') + '\n' + ' '.repeat(indent) + (isObject(value) ? '}' : ']');
}

const cells = {
  complete_cell: cellGenerator(seams),
  ports_1_and_2_disconnected: cellGenerator(seams.filter(([a, b]) => ![a, b].includes(1) && ![a, b].includes(2))),
};
const result = {
  release: 'one cell, exact; no run file is read (current Reciprocal Seam release 20261203-electric-seams-v1)',
  seed: 'none: every reading is an exact probability',
  inputs_sha256: {
    'large-defect-collider/docs/LSS/sphere-geometry.js': sha(join(LSS, 'sphere-geometry.js')),
    'large-defect-collider/docs/LSS/sphere-frame.js': sha(join(LSS, 'sphere-frame.js')),
    'model/executable_model/carrier.py': sha(join(RER, 'model/executable_model/carrier.py')),
    'model/experiments/joined_seam/replay.py': sha(join(RER, 'model/experiments/joined_seam/replay.py')),
  },
  collider_wiring_equals_registered_seams: sameWiring, kappa,
  cells: Object.fromEntries(Object.entries(cells).map(([name, cell]) =>
    [name, {O_click_probability_pulses_0_to_32: clickRecord(cell), B: readBattery(cell)}])),
};
writeFileSync(join(HERE, 'second-method.json'), compact(result) + '\n');
for (const [name, cell] of Object.entries(result.cells))
  console.log(name, cell.B.lines.map(l => [l.grid_line, +l.refined_centre.toFixed(7)]));
console.log('wiring equal:', sameWiring);
