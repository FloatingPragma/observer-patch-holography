// A controlled preparation on one booking. Exchange two input draws
// before they enter the Collider. No change to a reading or a decision.
import { strict as assert } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { inflateSync } from 'node:zlib';

const [root, kernel, arm, setting, repeat] = process.argv.slice(2);
const locate = setting.startsWith('loc-');
const [booking, launch, meter, bit] = setting.slice(4).split('-').map(Number);
if (locate) {
  assert(/^loc-\d+-\d+-\d+-[01]$/.test(setting) && repeat === undefined);
  assert(booking >= 4194093 && booking <= 4286093 && launch > 0 && meter < 480);
}
const front = setting.startsWith('front-');
const gates = [13, 32, 68, 70, 99, 257, 259, 288, 355, 420];
const chosen = setting.slice(6);
if (front) assert(['ref', 'both', ...gates.map(String)].includes(chosen));
const hand = repeat?.startsWith('hand-');
const fresh = !hand && repeat !== undefined;
if (fresh) assert(/^(0|[1-9]\d*)$/.test(repeat) && Number(repeat) < (front ? 64 : 128));
if (front && fresh) assert.equal(chosen, ['ref', '68', '99', 'both'][Number(repeat) % 4]);
const original = locate ? String(bit) : front ? '0000001000' : '1110';
const pattern = locate ? String(1-bit) : front ? gates.map((gate, i) => {
  const swap = chosen === 'both' ? [68, 99].includes(gate) : chosen === String(gate);
  return String(Number(original[i]) ^ Number(swap));
}).join('') : setting;
if (hand) assert(pattern === '1110' && /^hand-(0|[1-9]\d*)$/.test(repeat)
  && Number(repeat.slice(5)) < 192);
assert(['loom', 'spindle'].includes(arm) && (front || locate || /^[01]{4}$/.test(pattern)));
const git = (...args) => execFileSync('git', ['-C', root, ...args], {encoding: 'utf8'}).trim();
assert.equal(git('rev-parse', 'HEAD'), kernel);
assert.equal(git('status', '--porcelain'), '');
const load = name => import(pathToFileURL(resolve(root, name)));
const { Generator, defaultRng } = await load('docs/kernel/random.js');
const { simulate, Loom } = await load('docs/kernel/loom.js');
const { Spindle } = await load('docs/kernel/spindle.js');
const { LAWS, recordFiles, writeRecord, loadRecord, deliverAndAudit } = await load('tools/unison.mjs');
const seed = locate ? booking : 4286093;
const sites = locate ? [[launch, meter]]
  : front ? [375, 118, 232, 182, 434, 86, 212, 47, 207, 170].map(e => [1, e])
  : [[22, 407], [27, 407], [37, 87], [35, 87]];
const path = resolve('records', 'L2-' + seed);
const normal = Generator.prototype.normal;

function run() {
  const inflate = bytes => new Uint8Array(inflateSync(bytes));
  if (hand) {
    const exchange = arm === 'spindle' ? Spindle : Loom;
    const handStream = (arm === 'spindle' ? 638000 : 637000) + Number(repeat.slice(5));
    return simulate(2, seed, { exchange, handStream, inflate });
  }
  const detector = fresh && defaultRng([seed, front ? 939 : 929, Number(repeat)]);
  let calls = 0;
  let swaps = 0;
  // This process runs one arm. The generator produces each original
  // vector in full. Only the routing of paired opening draws can vary.
  function inputs(...args) {
    const values = normal.apply(this, args);
    const part = calls % 3;
    assert.equal(values.length, [960, 648, 480][part]);
    const t = Math.floor(calls++ / 3);
    if (fresh && part !== 0) return normal.apply(detector, args);
    if (part === 0) {
      for (let i = 0; i < sites.length; i++) {
        if (sites[i][0] !== t) continue;
        const e = sites[i][1];
        assert.equal(Number(values[e] > values[480 + e]), Number(original[i]));
        if (pattern[i] !== original[i]) {
          [values[e], values[480 + e]] = [values[480 + e], values[e]];
          swaps++;
        }
      }
    }
    return values;
  }
  if (fresh || pattern !== original) Generator.prototype.normal = inputs;
  try {
    const result = LAWS[arm].run(2, seed, {inflate});
    if (fresh || pattern !== original) {
      assert.equal(calls, 3 * result.log.passes);
      assert.equal(swaps, sites.filter((_, i) => original[i] !== pattern[i]).length);
    }
    return result;
  } finally {
    Generator.prototype.normal = normal;
  }
}

mkdirSync('records');
writeRecord(path, run());
const { row } = deliverAndAudit(loadRecord(path), path);
const replay = recordFiles(run());
for (const [file, bytes] of Object.entries(replay)) {
  assert.deepEqual(readFileSync(resolve(path, file)), Buffer.from(bytes));
}
writeFileSync('manifest.json', JSON.stringify({['L2-' + seed]: row}, null, 2) + '\n', {flag: 'wx'});
console.log(arm, pattern, row.writes, row.receipts[0].active_sha256);
