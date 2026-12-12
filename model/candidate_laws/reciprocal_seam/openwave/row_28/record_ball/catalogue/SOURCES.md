# Which openings did the clock comparison use?

Release `20261203-electric-seams-v1`, run `level202-r7904`, seed 2026120202, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. All three use filter **live**, shot **0** by ID. Read addresses as owner offset / gateway slot / material port. Row and seam indices start at zero.

| Pair | Row | Strict seam | First owner ↔ peer | Shared footprint |
|---|---:|---:|---|---:|
| [38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 1 | 9 | 1360103518/2/3 ↔ 1360103513/0/0 | 79044080310539 |
| [77348–77458](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0) | 6 | 6 | 1360241572/1/2 ↔ 1360241575/2/1 | 79044080724717 |
| [16875240–16875241](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/16875240-16875241/0) | 642 | 9 | 1559681541/1/2 ↔ 1559681543/0/1 | 79044679044624 |

Each has one strict seam. Incoming charges in thirds are (−3,0). The archived changes (+3,−3) leave the first owner neutral. The coefficient −1 gives X₀ = −3. Both endpoints link to one footprint. The [later comparison](README.md) uses matched copies. Neither coherent bookings nor later field readings are archived.

| Row | Quiet seam after one wait | Reply | Strict error limit | Matched control seam index, alternate shot | Matched first reply, alternate |
|---:|---|---:|---:|---|---|
| 1 | 1360103519/0/2 ↔ 1360103517/1/1 | 1/3 | 1/6 | 1, 5 | −1/12, 0 |
| 6 | 1360241574/0/8 ↔ 1360241241/2/10 | −1/3 | 1/6 | 4, 2 | −1/3, 0 |
| 642 | 1559681537/0/8 ↔ 1559681548/2/10 | 1/6 | 1/12 | 0, 2 | 1/6, 0 |

The quiet replies resolve the two sharp alternatives below the stated half-gaps. All three have pooled two-wait condition `any_real`. The matched controls change one input in the receiver's dependencies. On row 1 the matched receiver is **1360103510/2/8 ↔ 1360103516/0/10**, distinct from the quiet seam. Shot 2 yields a zero projection on every pair. Only shot 5 is the listed matched control on row 1.

The [Collider export](https://github.com/muellerberndt/large-defect-collider/blob/26555c8d51fde18d0161b14efdf7bf3d7a729aed/docs/LSS/reading-index.js) uses `research.preparations` for **species candidates**. Pair downloads carry the dossier header, selected shot, record and footprint links. The ranking shares this run and manifest. None of the three footprint IDs occurs in its lead evidence. No species credit, identity or transfer of a different preparation follows.

## Replay from the Collider root

Use the sibling RER checkout and mounted My Passport release. The bounded archive check passed on 11,913 offsets and 1,189 openings, including enrollment, reverse addresses, guards and both electric signs. The quiet check separately reproduced 485 first and four second replies.

~~~sh
node tools/data-receipts.mjs
node tools/build-reading-dossiers.mjs --verify
python3 -B tools/build-reading-footprints.py --verify
python3 -B tools/verify-reading-archive.py
python3 -B tools/verify-quiet-meters.py
node tools/verify-reading-index.mjs
node --input-type=module <<'JS'
import assert from 'node:assert/strict'
import {readFileSync} from 'node:fs'
import {linkFootprints} from './docs/LSS/reading-model.js'
const read = s => JSON.parse(readFileSync('docs/LSS/data/'+s+'.json'))
const [d,w,f] = ['dossiers','quiet-witness','footprint-links'].map(s => read('observer-readings/'+s))
const r = read('excitations/level202-r7904-lead-ranking')
assert.equal(r.native_manifest_sha256,d.manifest_sha256)
assert.equal(r.run,d.run)
for (const id of ['38077-38078','77348-77458','16875240-16875241']) {
  const p = d.pairs[id], [i,j] = p.replay.matched
  const q = w.panels.find(x => x.key === id+'/'+i)
  assert.deepEqual(p.archive.seams[i].slice(0,6),q.contact)
  const [h] = linkFootprints(p,f).filter(l => l.nonzero.includes(i))
  assert(!JSON.stringify(r.leads).includes(String(h.id)))
  console.log(p.row,id,h.id,q.key,q.contact,q.readings,p.replay.matched,
              p.archive.seams[j].slice(0,6),new Map(p.replay.shots).get(0))
}
JS
~~~
