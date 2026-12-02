/** Reproduce the deposited counters from the collider and authenticate each full reading. */
import { createHash } from 'node:crypto';
import { readFile, writeFile } from 'node:fs/promises';
import { join } from 'node:path';

const [checkout, flag] = process.argv.slice(2);
if (!checkout || process.argv.length > 4 || (flag && flag !== '--write')) {
  throw Error('Usage: node replay.mjs COLLIDER_CHECKOUT [--write]');
}
const site = join(checkout, 'docs', 'LSS');
const digest = data => createHash('sha256').update(data).digest('hex');
async function input(name, sha, isText = false) {
  const raw = await readFile(join(site, name));
  const canonical = isText ? Buffer.from(raw.toString('utf8').replaceAll('\r\n', '\n')) : raw;
  if (digest(canonical) !== sha) throw Error('Collider input differs: ' + name);
  return canonical;
}
const source = await input('recoil-spectrum.js', '9b0d9e200cc8fe969ebd2ae267aa8702cd9a1fafc67748f619aa5fdcd297b367', true);
const routes = await input('data/colour-routes.json', '27e0be495d0a889398fd740d5c5cf228dbf723b18070ceda8d9701b7f765b0e4', true);
const wasm = await input('engine/exchange.wasm', '5f8f8c1d1b2c2270445c042c6b9a33fceb6eca9a448b595edb7bdf54fa37db36');
const receipts = await input('data/momentum-receipts.bin', '187325f8bbc5eab0368f96f0e80cf53706d1926e5522375223f48053320b1fcf');
const { momentumMenu, momentumTrial } = await import('data:text/javascript;base64,' + source.toString('base64'));
const api = (await WebAssembly.instantiate(wasm)).instance.exports;
const menu = momentumMenu(JSON.parse(routes));
if (receipts.length !== 32 * menu.length) throw Error('Incomplete receipt register');
const rows = [];
for (const [i, cfg] of menu.entries()) {
  const { reading: r } = momentumTrial(cfg, api);
  if (digest(JSON.stringify(r)) !== receipts.subarray(i * 32, (i + 1) * 32).toString('hex')) {
    throw Error('Replayed reading differs at ' + cfg.id);
  }
  const net = r.current_hits.reduce((total, [forward, reverse]) => total + forward - reverse, 0);
  rows.push(JSON.stringify([cfg.board, cfg.fixture, cfg.n, cfg.instrument, cfg.mode,
    ...r.translation_hits, ...r.early_clock_hits, ...r.final_clock_hits, net]));
}
const target = new URL('./counters.jsonl', import.meta.url);
const result = rows.join('\n') + '\n';
if (flag === '--write') await writeFile(target, result);
else if ((await readFile(target, 'utf8')).replaceAll('\r\n', '\n') !== result) throw Error('OPH counters differ');
console.log(rows.length + ' full collider receipts verified');
