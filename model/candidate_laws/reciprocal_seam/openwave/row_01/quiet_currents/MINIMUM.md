# How many reports preserve the first comparison?

**500 signed first increments retain every linear combination of the
481 target currents recoverable from this listener bank.** Add 15
individual reports at the target contacts and all 481 currents follow.
This retrospective reduction uses the [same opening and controls](README.md).
The minimum was known from an independent calculation before writing
the [verifier](minimal.py).

## Exactly what counts

Take [the pinned panels](DESIGN.md) for Level 202, radius 7,904, shot 0,
release `20261203-electric-seams-v1`, run manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
A report is the first electric increment on one listed seam between
included faces, with at least one endpoint uninvolved in any strict
repair. An observer at the opposite end reverses the sign. There are
54,236 informative entries before removing repetitions. Keep the same
geometry, strict flags, common magnetic reference and zero quiet openings.
Each of the 5,185 strict contacts has an independent unknown real current.
No product labels, sign bounds or common charge menu enter the choice.

The comparison counts scalar reports from this fixed menu. A single
message containing several readings still costs one report per reading.
The result concerns exact data. It gives no minimum for noisy recovery,
other waits, additional direct measurements or processing at the source.

## Lower bound and construction

Let R be the rows kept in one connected group of contacts. Two strict
contacts are joined if some allowed reading involves both. Distinct
groups have disjoint unknowns and no row crosses groups. If N is the
set of nuisance columns outside the targets, the number of independent
target contrasts determined by R is

    d(R) = rank(R) − rank(R restricted to columns N).

Indeed, restrict the row span to N. Its kernel consists of exactly
the rows that depend on targets alone. A linear contrast outside the
row span changes on some invisible perturbation of the opening.

Remove zero rows and keep the first representative of each proportional
row. In each group, compute d for the full bank. Starting at that size,
try every subset in lexicographic order until d reaches the full value.
A subset can only lose contrasts, so matching dimension preserves them
all. Every smaller subset fails. The independent minima therefore add.

| Contrasts in a group | Minimum reports | Groups |
|---:|---:|---:|
| 1 | 1 | 350 |
| 1 | 2 | 19 |
| 2 | 2 | 32 |
| 2 | 3 | 15 |
| 3 | 3 | 1 |

The groups give 466 independent contrasts. The selected reports fix
450 individual currents directly. The remaining 15 dimensions require
at least 15 more scalar linear readings. With exactly 15 supplements
on target coordinates, preserving all 466 contrasts is necessary.
The verifier chooses independent target coordinates in address order,
then checks every prediction against the archived openings. This
establishes the size of the readout needed for this reconstruction.
The [charge assignment](../catalogue_pairs/SELECTION.md) remains a
separate question.

## Replay

From RER with the same Collider checkout as the [full comparison](README.md),
use Python and Node. The verifier uses exact fractions.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.quiet_currents.minimal
python3 -B -m "$m"
python3 -B -m "$m" --list
~~~

The compact JSON lists `first` as zero-based [panel, tap] positions in
the [extracted archive](../../../particles/observer_census/free_field/rest_term/patches.json.gz),
oriented from the first listed endpoint. The `direct` pairs are owner
addresses, oriented from the smaller address. SHA-256 of this output
including its final newline is
`77ea4e98c3dd550d6a150bf6ee6f9c30568aad5322646f932a81464c8a0de081`.
