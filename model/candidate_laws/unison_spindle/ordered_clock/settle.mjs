// Repeat the controlled full settlement with fresh hand errors only.
import { strict as check } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { inflateSync } from 'node:zlib';

const [root, kernel, index] = process.argv.slice(2);
const i = Number(index);
check(Number.isInteger(i) && i >= 192 && i < 288);
const git = (...args) => execFileSync('git', ['-C', root, ...args], {encoding: 'utf8'}).trim();
check.equal(git('rev-parse', 'HEAD'), kernel);
check.equal(git('status', '--porcelain'), '');
const load = name => import(pathToFileURL(resolve(root, name)));
const { Spindle } = await load('docs/kernel/spindle.js');
const { simulate, Loom } = await load('docs/kernel/loom.js');
const { recordFiles, writeRecord, loadRecord, deliverAndAudit } = await load('tools/unison.mjs');

// The only change is the missing free turn in interact().
// The delivery protocol calls tick with its own mask as usual.
class Stopped extends Spindle {
  tick(active = null) {
    if (active !== null) super.tick(active);
  }
}
const key = 'L2-4286093';
const inflate = bytes => new Uint8Array(inflateSync(bytes));
const runs = [['spindle', Spindle, 638000], ['loom', Loom, 637000]];
if (i < 240) runs.push(['stopped', Stopped, 639000]);
for (const [arm, exchange, start] of runs) {
  const path = resolve(arm, 'records', key);
  mkdirSync(resolve(arm, 'records'), {recursive: true});
  const run = () => simulate(2, 4286093, {exchange, handStream: start+i, inflate});
  writeRecord(path, run());
  const {row} = deliverAndAudit(loadRecord(path), path);
  for (const [file, bytes] of Object.entries(recordFiles(run()))) {
    check.deepEqual(readFileSync(resolve(path, file)), Buffer.from(bytes));
  }
  writeFileSync(resolve(arm, 'manifest.json'), JSON.stringify({[key]: row}, null, 2)+'\n', {flag: 'wx'});
}
