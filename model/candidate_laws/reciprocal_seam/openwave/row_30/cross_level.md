# The same journal measurement on the complete Level 13 sphere

The Level 13 test uses observer 0. Its run includes all 1,342,177,280 observers and its own journal reaches its seal. The comparison uses versions 0, 1 and 2 of that journal. For Level 202, the same versions of the registered central observer lie inside the radius-3,000 certified core. Each receiver recorded one originating reading at version 0, three at version 1 and five at version 2.

The replay checks the two original journal archives, the registered material records and both endpoint votes on every seam used. Two literal exchanges of initial tagged readings in native slot order reproduce the actual origin, sharp load, first version and receiving slot in all nine central entries on each level. A separate direction check reconstructs each neighbouring receiver's two-version journal and reads the central origin there. Reciprocal enrollment makes the arrival versions symmetric. The ingress, origin identity and transported load retain their own direction. At Level 13 the central origin's initially measured load was zero and observers could nevertheless record its arrival.

At each complete three-neighbour stencil, let the readout be one when the receiver has learned the tag. Alternatively, count only its first arrival in the specified version. Check the signed relation

    f(2) − 2 f(1) + f(0) = a Σ_peer [f_peer(1) − f(1)] − b f(1).

Allow both coefficients to have either sign. Solve two independent rows exactly and predict every other eligible row. [Stencils, receiver addresses and exact fractions](cross_level.json)

| Instrument | Coefficients from two rows on each level | Contradictory sites on Level 13 | Contradictory sites on Level 202 |
|---|---|---:|---:|
| Retained tag | a = 1/2, b = 0 | 4 | 3 |
| First arrival | a = 1/3, b = 1 | 4 | 3 |
| Positive control, a supplied wave amplitude | a = 1/4, b = 1/8 | 0 | 0 |

The control propagates a numeric amplitude using a discrete massive wave equation on the same enrolled stencils. It exercises the signs, coefficient solver, temporal differences and held-out residuals. The measured tag indicators fail that equation on both levels. The whole-sphere replication removes the slice boundary as an explanation of this particular disagreement. The calculation uses journal versions. The central observers have no material clock reading for these intervals. An effective matter-field test requires a measurement that can distinguish dispersion laws, for example a clocked retarded spectrum at several independently resolved wavelengths.

## Reproduction

Run Python 3.11 or later with NumPy. The original central receipts, Level 202 journal and input digests are in the [pinned v3 runs directory](https://github.com/FloatingPragma/observer-patch-holography/tree/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/runs). The [Level 13 central journal](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level13/level13-observer0-journal.npz) is streamed directly, with bounded memory. The original packed Level 13 material used by v3 is bound by the [whole-sphere identity receipt](../../../reciprocal_seam_history/coupled_v2/level13-material-identity.json). From its private v2 `level13/manifest.json` supply the five archived files named in the result's `level13_shards_sha256`, from the private dataset in one directory. The Level 202 material files used are `keys.u64`, `core-mask.u8`, `neighbors.u32` and `rows.u8`. [Earlier registered input digests](https://github.com/FloatingPragma/observer-patch-holography/tree/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/runs)

~~~sh
python3 -B cross_level.py --runs /path/to/archived-v3-runs --level13-shards /path/to/shards \
    --level13-manifest /path/to/level13/manifest.json \
    --level13-journal /path/to/level13-observer0-journal.npz \
    --level202-material /path/to/level202-r3000/material --verify
~~~
