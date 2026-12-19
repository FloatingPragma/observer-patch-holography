// One full booking in each law. Only the two input labels and, for
// the independent reading, the specified detector streams can change.
import { strict as check } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { inflateSync } from 'node:zlib';

const [root, kernel, index, ...sites] = process.argv.slice(2);
const i = Number(index);
check(Number.isInteger(i) && i >= 0 && i < 96);
const seed = 5106093 + 1000*i;
const key = 'L2-' + seed;
const [a, b] = sites.map(Number);
if (sites.length) {
  check(sites.length === 2 && a !== b);
  for (const x of [a, b]) check(Number.isInteger(x) && x >= 0 && x < 320);
}
const git = (...args) => execFileSync('git', ['-C', root, ...args], {encoding: 'utf8'}).trim();
check.equal(git('rev-parse', 'HEAD'), kernel);
check.equal(git('status', '--porcelain'), '');
const load = name => import(pathToFileURL(resolve(root, name)));
const { Generator, defaultRng } = await load('docs/kernel/random.js');
const { simulate, Loom } = await load('docs/kernel/loom.js');
const { Spindle } = await load('docs/kernel/spindle.js');
const { LAWS, recordFiles, writeRecord, loadRecord, deliverAndAudit } = await load('tools/unison.mjs');
const inflate = bytes => new Uint8Array(inflateSync(bytes));

function run(law, name) {
  if (name === '11') return LAWS[law].run(2, seed, {inflate});
  const fresh = name === 'test';
  const low = fresh ? 2*(i % 2) : Number(name[0]);
  const detector = defaultRng([seed, 953]);
  const { integers, normal } = Generator.prototype;
  let starts = 0, calls = 0;
  Generator.prototype.integers = function(...args) {
    const input = integers.apply(this, args);
    check.deepEqual(args, [7, 320]);
    check.equal(++starts, 1);
    for (const x of [a, b]) check(input[x] >= 1 && input[x] <= 5);
    input[a] = 3*low;
    input[b] = 6 - 3*low;
    return input;
  };
  if (fresh) Generator.prototype.normal = function(...args) {
    const draws = normal.apply(this, args);
    const part = calls++ % 3;
    check.equal(draws.length, [960, 648, 480][part]);
    return part === 0 ? draws : normal.apply(detector, args);
  };
  try {
    const options = law === 'spindle'
      ? {exchange: Spindle, handStream: 638953} : {exchange: Loom, handStream: 637953};
    const result = fresh ? simulate(2, seed, {...options, inflate}) : LAWS[law].run(2, seed, {inflate});
    check.equal(starts, 1);
    check.equal(calls, fresh ? 3*result.log.passes : 0);
    return result;
  } finally {
    Generator.prototype.integers = integers;
    Generator.prototype.normal = normal;
  }
}

for (const name of sites.length ? ['02', '20', 'test'] : ['11']) {
  for (const law of ['spindle', 'loom']) {
    const base = resolve(name, law);
    const path = resolve(base, 'records', key);
    writeRecord(path, run(law, name));
    const {row} = deliverAndAudit(loadRecord(path), path);
    for (const [file, bytes] of Object.entries(recordFiles(run(law, name)))) {
      check.deepEqual(readFileSync(resolve(path, file)), Buffer.from(bytes));
    }
    writeFileSync(resolve(base, 'manifest.json'), JSON.stringify({[key]: row}) + '\n', {flag: 'wx'});
  }
}
