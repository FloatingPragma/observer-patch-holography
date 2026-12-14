# Two local answers test the whole four-home return

**Both original lower holders ask if they hold a lower after one sweep.** Exactly two lowers and two uppers occupy these four homes. Two yes answers recover the whole placement. That is also the full return in the registered tree sector because the initial exterior and final labels fix every internal electric reading. No question is asked in flight. Count every miss.

[Experiment](pair_return.py) · [Counts and calibration](pair_return.json) · [Independent checks](test_pair_return.py) · [Energy implication of the return probability](group_return.md)

## Which pairs

Use Level 202, radius 13,952, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [group census](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/collective.json) splits the [bridge records](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/weak.json) into 912,518 links forming groups of two repairs and 307,890 links inside larger groups. Count only the former. Of the two-repair groups 409,913 have the separate isolated-footprints flag. The census also flags 190 open groups, 23 of them larger, leaving 167 open pairs. Physical isolation is supplied in **every** trial, including those 167. The histogram alone does not assign individual IDs.

Write H–A–C–D for the four holders. H–A and C–D are strict repairs. A–C is quiet. Use their sharp settled lower and upper labels and local priority flags on fresh copies. Hold the exterior fixed within each comparison. Each holder counts continuing records including waits. The detector is a simulated follow-up to the primary, with no measured mass or binding assignment.

| Quiet bridge at launch | Two counts | Three counts | Total | Both yes at f=0 | Both yes at f=−1 |
|---|---:|---:|---:|---:|---:|
| Like | 194,644 | 261,463 | 456,107 | .25030201 | .25003356 |
| Unlike | 193,625 | 262,786 | 456,411 | .12522658 | .12502517 |

## One sweep

Use the [strict calibration](../rest_reference/formation_cost.md). Supply f before repair from the former double to the former vacancy. In that orientation a write gives f+3 and leaves upper then lower, otherwise f and lower then upper. On the quiet contact supply f from lower to upper when unlike, A to C when like. No reading is transferred across different exterior calibrations.

One sweep visits each edge once. The two outer contacts share a count when both precede or both follow the middle one. Otherwise all three counts are separate. A transfer across any edge changes the number of lowers on one side of its cut. No later contact in that sweep can undo it. Hence only the history without transfers contributes to full return. At a like contact the stay probability is one. At each unlike contact the two-word rotation gives

    g = π/4,    w² = g² + [(2f+3)/72]²,    r = 1−(g sin(w)/w)².

The two strict edges always start unlike, so the answer is r² or r³. Disjoint contacts factor because each swap updates only its own field. The calculation evolves all six placements including the waiting electric terms for all 56 distinct patterns and both fields. Absolute frequency errors below .0001 suffice to resolve the two field predictions in either class, assuming exact calibrations.

**Failing detector.** Asking only whether H and D match their original labels misses an exchange on an unlike middle link. If k strict contacts precede it, the excess match probability is exactly rᵏ(1−r), above .125 here. Earlier strict contacts must stay. After the central transfer the remaining strict contacts have like labels. For example one earlier strict contact gives a false return of about one quarter. At f=0 the replay checks the two outer lower rates and their joint rate against all 56 first-sweep Collider panels within 10⁻¹².

## Reproduce

The projection stores each six-component pattern (writes into A,C, settled charges there in units of e, then two strict-before-bridge flags), counts (in pairs, in larger) for flag false then true, and the three outer frequencies. Both source file digests are pinned. The first command uses the included projection. For an independent extraction append `--data` and the path to the Collider's `docs/LSS/data/reciprocal_seam_v4` directory.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.pair_return"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_pair_return"
~~~
