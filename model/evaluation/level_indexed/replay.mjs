// Level-indexed repair v0.1, ordinary paid service.
// Flatten these three files from muellerberndt/large-defect-collider at
// 87b8d947ec9a925f1cfc03938951d7f7b4cc3b9a into the directory given below.
import assert from 'node:assert/strict';
import { createHash } from 'node:crypto';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';

const hashes = {
  // docs/kernel/level-indexed/
  'kernel.js': '24a0c7d25cea4d126530554e05d9f4d98341bf0dcbd4c06691191dd1ce9392d6',
  'inputs.json': 'e81778cfbc5019da62d996c343b4d609eacc77dd2edeef329b6c7bce02408d07',
  // docs/player/
  'level-clocks-data.js': '09a8da6c3ca80a09e7ec859d52dad71eec9b1131a866ba666b73c48b89f0e4dc',
};

// Opening hypothesis. NumPy default_rng(seed).integers(3, size=41, dtype=np.int32).
// The check below compares the observed payment words independently at both sites.
const hands = new Map([
  [1541, [2,2,0,0,1,1,2,1,2,1,0,2,2,1,2,2,0,1,1,2,1,1,2,2,0,0,2,0,0,1,2,0,2,2,0,2,1,1,0,1,0]],
  [1542, [0,2,1,2,2,0,1,2,2,1,1,1,1,0,2,0,0,0,2,2,2,0,0,1,1,0,0,1,0,2,1,2,0,0,0,1,1,1,0,0,1]],
]);

export async function loadReplay(directory) {
  function checked(name) {
    const bytes = readFileSync(join(directory, name));
    assert.equal(createHash('sha256').update(bytes).digest('hex'), hashes[name], name);
    return bytes;
  }
  const { openings } = JSON.parse(checked('inputs.json'));
  const { neighbours } = openings;
  const contacts = JSON.parse(readFileSync(new URL('./contacts.json', import.meta.url)));
  assert.deepEqual(neighbours.near.slice(0, 3*38), contacts.flat());
  assert.deepEqual(neighbours.inactive, [38,39]);
  const data = checked('level-clocks-data.js').toString();
  const prefix = 'const levelClockEvidence = ';
  assert.ok(data.startsWith(prefix) && data.endsWith(';\n'));
  const { cases } = JSON.parse(data.slice(prefix.length, -2));
  // Import precisely the verified bytes of the upstream, self-contained ES module.
  const { settle } = await import('data:text/javascript;base64,' + checked('kernel.js').toString('base64'));
  const banks = new Map();
  for (const [seed, hand] of hands) {
    const reverse = seed === 1542;
    const bank = settle({ ...neighbours, hand }, { stock: 4, reverse });
    banks.set(seed, { bank, reverse });
  }

  // Each run starts with the cleared hands and one resident at every working
  // register. The public kernel starts labels and auxiliary pages afresh.
  // Only payment opcodes are compared. Extra lists one site per additional unit.
  function run(seed, units0, units2, extra = []) {
    assert.ok(banks.has(seed), 'Unknown opening');
    assert.ok([units0, units2].every(n => Number.isSafeInteger(n) && n >= 0));
    assert.ok(Array.isArray(extra));
    const { bank, reverse } = banks.get(seed);
    const grants = Array(units0).fill(0).concat(Array(units2).fill(2), extra);
    return settle({ ...neighbours, hand: bank.hand }, { stock: 1, reverse, grants });
  }

  const pending = new Set(['1541-0', '1541-2', '1542-0', '1542-2']);
  for (const { seed, source, dose, reversed, readers } of cases) {
    assert.ok(pending.delete(`${seed}-${source}`));
    const { bank, reverse } = banks.get(seed);
    assert.equal(reverse, reversed);
    assert.equal(dose, 64800);
    const { tape, start } = run(seed, source === 0 ? dose : 0, source === 2 ? dose : 0);
    for (const h of [28, 31]) {
      const { openBook, openCredit, words } = readers[h];
      assert.equal(bank.start[h + 1] - bank.start[h], openBook);
      assert.equal(Number(bank.credit[h]), openCredit);
      const saved = Buffer.from(words, 'base64');
      assert.equal(start[h + 1] - start[h], saved.length);
      const mismatch = saved.findIndex((byte, i) => (byte & 7) !== (tape[start[h] + i] & 7));
      assert.equal(mismatch, -1, `seed ${seed}, source ${source}, reader ${h}, entry ${mismatch + 1}`);
    }
  }
  assert.equal(pending.size, 0);
  function ordinary(name) {
    const opening = openings[name];
    return {opening, release: options => settle(opening, options)};
  }
  return { run, cases, ordinary, settle };
}

if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) {
  if (process.argv.length !== 3) throw Error('Usage: node replay.mjs DIRECTORY');
  await loadReplay(process.argv[2]);
  console.log('Verified three LDC files, opening counts and eight complete payment opcode suffixes.');
}
