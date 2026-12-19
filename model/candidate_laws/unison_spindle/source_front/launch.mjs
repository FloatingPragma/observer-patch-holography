// Isolate each preparation. Exchange the first comparison draws on
// selected contacts. The entire law, consent and deliveries run twice.
import { strict as check } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { inflateSync } from 'node:zlib';

const [root, kernel, key, ...ids] = process.argv.slice(2);
const seed = Number(key.slice(3));
check(key === 'L2-' + seed && seed >= 5202093 && seed < 5330093 && seed % 1000 === 93);
const contacts = ids.map(Number);
check.equal(new Set(contacts).size, contacts.length);
for (const e of contacts) check(Number.isInteger(e) && e >= 0 && e < 480);
const git = (...args) => execFileSync('git', ['-C', root, ...args], {encoding: 'utf8'}).trim();
check.equal(git('rev-parse', 'HEAD'), kernel);
check.equal(git('status', '--porcelain'), '');
const load = name => import(pathToFileURL(resolve(root, name)));
const { Generator, defaultRng } = await load('docs/kernel/random.js');
const { LAWS, recordFiles, writeRecord, loadRecord, deliverAndAudit } = await load('tools/unison.mjs');
const inflate = bytes => new Uint8Array(inflateSync(bytes));

function run(law) {
  if (!contacts.length) return LAWS[law].run(2, seed, {inflate});
  const normal = Generator.prototype.normal;
  const detector = defaultRng([seed, 979]);
  let calls = 0;
  Generator.prototype.normal = function(...args) {
    // Consume every original vector to preserve later openings.
    const values = normal.apply(this, args);
    const part = calls++ % 3;
    check.equal(values.length, [960, 648, 480][part]);
    if (part !== 0) return normal.apply(detector, args);
    if (calls === 1) {
      for (const e of contacts) {
        [values[e], values[e+480]] = [values[e+480], values[e]];
      }
    }
    return values;
  };
  try {
    const result = LAWS[law].run(2, seed, {inflate});
    check.equal(calls, 3*result.log.passes);
    return result;
  } finally {
    Generator.prototype.normal = normal;
  }
}

for (const law of ['spindle', 'loom']) {
  const base = resolve(law);
  const path = resolve(base, 'records', key);
  writeRecord(path, run(law));
  const {row} = deliverAndAudit(loadRecord(path), path);
  for (const [file, bytes] of Object.entries(recordFiles(run(law)))) {
    check.deepEqual(readFileSync(resolve(path, file)), Buffer.from(bytes));
  }
  writeFileSync(resolve(base, 'manifest.json'), JSON.stringify({[key]: row}) + '\n', {flag: 'wx'});
}
