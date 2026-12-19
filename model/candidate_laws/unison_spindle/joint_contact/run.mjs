// Spindle with the first port comparison and the free opening in one exponential.
import { strict as check } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { inflateSync } from 'node:zlib';

const [root, commit, arg, label] = process.argv.slice(2);
const git = (...args) => execFileSync('git', ['-C', root, ...args], {encoding: 'utf8'}).trim();
check.equal(git('rev-parse', 'HEAD'), commit);
check.equal(git('status', '--porcelain'), '');
const load = name => import(pathToFileURL(resolve(root, name)));
const { Spindle, G } = await load('docs/kernel/spindle.js');
const { THETA } = await load('docs/kernel/versions.js');
const { H } = await load('docs/kernel/ports.js');
const { S } = await load('docs/kernel/connection.js');
const { simulate, Loom } = await load('docs/kernel/loom.js');
const { eighInto } = await load('docs/kernel/lapack.js');
const { gemv5N, gemv5T } = await load('docs/kernel/blas.js');
const { recordFiles, writeRecord, loadRecord, deliverAndAudit } = await load('tools/unison.mjs');

function conjugate(a, offset, b) {
  for (let j = 0; j < 50; j += 2) {
    b[j] = a[offset+j];
    b[j+1] = -a[offset+j+1];
  }
}

class Joint extends Spindle {
  #settings = null;
  #edge;

  constructor(...args) {
    super(...args);
    this.#edge = new Int32Array(this.n).fill(-1);
    this.order.forEach(([i, j], k) => {
      if (this.visits[i][0] === j) this.#edge[i] = this.idx[k];
      if (this.visits[j][0] === i) this.#edge[j] = this.idx[k];
    });
    check(this.#edge.every(e => e >= 0));
  }

  turns(lo, hi) {
    check.equal(this.#settings, null);
    const turns = super.turns(lo, hi);
    this.#settings = {lo, hi, turns};
    return turns;
  }

  tick(active = null) {
    if (!this.#settings) {
      // Delivery has no port comparison.
      check(active !== null);
      return super.tick(active);
    }
    check.equal(active, null);
    const {lo, hi, turns} = this.#settings;
    this.#settings = null;
    const h = new Float64Array(50), basis = new Float64Array(50), adj = new Float64Array(50);
    const w = new Float64Array(5), v = new Float64Array(10), out = new Float64Array(10);
    const mode = new Float64Array(18);
    for (let i = 0; i < this.n; ++i) {
      const e = this.#edge[i];
      const lower = i < this.visits[i][0];
      const z = (lower ? 1 : -1)*Math.sqrt(S)*(lo[e]-hi[e])/2;
      // Both generators preserve the triplet and doublet exactly.
      for (const [offset, n] of [[0, 3], [3, 2]]) {
        for (let row = 0; row < n; ++row) {
          for (let j = 0; j < 2*n; ++j) {
            const k = 12*offset+10*row+j;
            h[2*n*row+j] = z*H[this.port[e]][k]-THETA*G[k];
          }
        }
        eighInto(h, 0, n, w, offset, mode, 0);
        for (let row = 0; row < n; ++row) {
          basis.set(mode.subarray(2*n*row, 2*n*(row+1)), 12*offset+10*row);
        }
      }
      conjugate(basis, 0, adj);
      gemv5T(adj, 0, this.word, 10*i, v, 0);
      for (let k = 0; k < 5; ++k) {
        const c = Math.cos(w[k]), s = Math.sin(w[k]);
        const re = v[2*k], im = v[2*k+1];
        v[2*k] = c*re-s*im;
        v[2*k+1] = c*im+s*re;
      }
      gemv5N(basis, 0, v, 0, out, 0);
      // The unmodified contact code applies this home's first pulse next.
      // Undo that factor here. The link register keeps its normal setting.
      if (lower) {
        conjugate(turns, 50*e, adj);
        gemv5T(adj, 0, out, 0, this.word, 10*i);
      } else {
        gemv5N(turns, 50*e, out, 0, this.word, 10*i);
      }
    }
  }
}

const level = Number(arg), seed = Number(label);
check([1, 2].includes(level) && Number.isSafeInteger(seed));
const key = 'L' + level + '-' + seed;
const inflate = b => new Uint8Array(inflateSync(b));
const manifest = {};
for (const [arm, exchange, handStream] of [
  ['joint', Joint, 640], ['spindle', Spindle, 638], ['loom', Loom, 637],
]) {
  const run = () => simulate(level, seed, {exchange, handStream, inflate});
  const dest = resolve(arm, 'records', key);
  writeRecord(dest, run());
  const {row} = deliverAndAudit(loadRecord(dest), dest);
  for (const [file, bytes] of Object.entries(recordFiles(run()))) {
    check.deepEqual(readFileSync(resolve(dest, file)), Buffer.from(bytes));
  }
  for (const file of ['home.json', 'pass.npz']) {
    if (arm !== 'joint') check.equal(row.files[file], manifest.joint.files[file]);
  }
  manifest[arm] = row;
}
writeFileSync('manifest.json', JSON.stringify(manifest)+'\n', {flag: 'wx'});
