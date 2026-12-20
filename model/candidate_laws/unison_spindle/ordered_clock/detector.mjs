// Separate apparatus comparisons on the same recorded preparation.
import { strict as check } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { inflateSync } from 'node:zlib';

const [root, kernel, label] = process.argv.slice(2);
const index = Number(label);
check(Number.isInteger(index) && index >= 0 && index <= 288);
const git = (...args) => execFileSync('git', ['-C', root, ...args], {encoding: 'utf8'}).trim();
check.equal(git('rev-parse', 'HEAD'), kernel);
check.equal(git('status', '--porcelain'), '');
const load = name => import(pathToFileURL(resolve(root, name)));
const { Spindle, RATIO } = await load('docs/kernel/spindle.js');
const { TEST } = await load('docs/kernel/weave.js');
const { N } = await load('docs/kernel/ports.js');
const { simulate } = await load('docs/kernel/loom.js');
const { recordFiles, writeRecord, loadRecord, deliverAndAudit } = await load('tools/unison.mjs');
const design = JSON.parse(readFileSync(new URL('./detector.json', import.meta.url), 'utf8'));
const shifted = index >= 256;
const ordinary = index === 288;
const handStream = ordinary ? 638 : 641000+index;
const key = 'L2-4286093';
const inflate = bytes => new Uint8Array(inflateSync(bytes));

function advance(word, theta) {
  const x = word.slice(780, 790);
  const a = N[1];
  const fixed = [0, 1].map(k => a.reduce((s, u, j) => s+u*x[2*j+k], 0));
  for (let j = 0; j < 5; j++) {
    const z = a[j] ?? 0;
    const t = j < 3 ? theta : RATIO*theta;
    const c = Math.cos(t);
    const s = Math.sin(t);
    const re = x[2*j]-z*fixed[0], im = x[2*j+1]-z*fixed[1];
    word[780+2*j] = z*fixed[0]+c*re+s*im;
    word[781+2*j] = z*fixed[1]+c*im-s*re;
  }
}

check.equal(TEST.length, 2);
check(Math.abs(design.axis.reduce((s, x) => s+x*x, 0)-1) < 1e-12);
TEST.push(new Float64Array(design.axis));
let changes;
class Probe extends Spindle {
  #report = -1;
  #duringContacts = false;

  interact(...args) {
    this.#report++;
    this.#duringContacts = true;
    try {
      return super.interact(...args);
    } finally {
      this.#duringContacts = false;
    }
  }

  tick(active = null) {
    if (this.#duringContacts && this.#report === 38 && shifted) {
      check.equal(active, null);
      active = new Uint8Array(this.n).fill(1);
      active[66] = 0;
    }
    super.tick(active);
  }

  read(ask) {
    if (!this.#duringContacts || this.#report !== 38) return super.read(ask);
    check(ask[78]);
    check.equal(this.basis[78], 0);
    changes++;
    if (shifted) advance(this.word, design.angle);
    if (!ordinary) this.basis[78] = 2;
    try {
      return super.read(ask);
    } finally {
      this.basis[78] = 0;
    }
  }
}

const run = () => {
  changes = 0;
  const result = simulate(2, 4286093, {exchange: Probe, handStream, inflate});
  check.equal(changes, 1);
  return result;
};
mkdirSync('records');
const path = resolve('records', key);
writeRecord(path, run());
const {row} = deliverAndAudit(loadRecord(path), path);
for (const [file, bytes] of Object.entries(recordFiles(run()))) {
  check.deepEqual(readFileSync(resolve(path, file)), Buffer.from(bytes));
}
writeFileSync('manifest.json', JSON.stringify({[key]: row})+'\n', {flag: 'wx'});
