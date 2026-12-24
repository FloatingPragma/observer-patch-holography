// Check independent native LDC deliveries against the candidate's journal.
import {readFileSync} from 'node:fs';
import {join, resolve} from 'node:path';
import {fileURLToPath, pathToFileURL} from 'node:url';
import {deepStrictEqual} from 'node:assert';
const here = process.argv[3] ? resolve(process.argv[3]) : fileURLToPath(new URL('.', import.meta.url));
const ldc = file => import(pathToFileURL(resolve(process.argv[2], file)));
const {loadRecord} = await ldc('tools/arc.mjs');
const {receipts} = await ldc('docs/arc/kernel/deliver.js');
const manifest = JSON.parse(readFileSync(join(here, 'manifest.json')));
for (const [key, row] of Object.entries(manifest)) {
  const {log, codes, tape, book} = loadRecord(join(here, 'records', key));
  const got = receipts(log, codes, tape, book, [0, log.faces.length - 1]);
  deepStrictEqual(got, row.receipts);
  console.log(key, got[0].active_sha256);
}
