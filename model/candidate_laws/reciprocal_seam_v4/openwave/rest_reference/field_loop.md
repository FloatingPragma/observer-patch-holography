# Can six neighbours determine the starting field?

**Their records leave one circulation free on this loop.** The same archived +3 repair can increase or decrease the electric term. On a fresh isolated pair with that opening, the energy spread is exactly π/4 radians per continuing count for every fixed starting field. The mean above the lowest mode can approach zero.

[Six records and predictions](field_loop.json) · [Reader](field_loop.py) · [Controls](test_field_loop.py) · [Isolated comparison](../row_02/stationary_cost.md)

## What the neighbours compared

Use [Level 202, radius 13,952](../slice202/receipts/level202-r13952/manifest.json), release `20261203-electric-seams-v1`, seed 2026120202, sharp shot 0. The manifest SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The first [selected triple](../slice202/long_13952.json) lies on this enrolled loop. Addresses are native offsets. Each row reads from the first end in thirds of the electric unit. The other end reports the opposite change.

| From | To | Slots | Primary change | Idle outward, return |
|---|---|---|---:|---|
| H 1442341236 | A 1442341204 | 2, 0 | +3 | — |
| A 1442341204 | B 1442341207 | 1, 2 | 0 | +3, 0 |
| B 1442341207 | 1442341205 | 0, 1 | 0 | — |
| 1442341205 | 1442341238 | 2, 0 | 0 | — |
| 1442341238 | 1442341239 | 1, 1 | 0 | −3, 0 |
| 1442341239 | H 1442341236 | 2, 1 | 0 | — |

H had the double and A the vacancy. The strict opening left the upper at H and lower at A. The [archive definition](../slice202/receipts/level202-r13952/material/electric-summary.json) and [producer](../../../reciprocal_seam/coupled/electric_run.cpp) give changes relative to the prepared seam. The idle exchanges use separate copies. Observer 0 received initial loads, which supply no further field reading.

Add the same number to the six starting fields in the orientations shown and subtract it in reverse. One incoming and one outgoing change cancel at every home. The strict write depends on the charge difference, as do both idle exchanges and resets. All these reports stay fixed. This works on top of any background even if the starting divergences were known exactly. Omitting one edge from the shift changes two divergences. With the off-loop links fixed, the six-column incidence matrix has rank five, so this exhausts the freedom **on this loop**.

Call the incoming H→A field f. The electric term on this contact changes by ((f+3)²−f²)/108. The sign depends on f. An absolute field measurement or a specified field preparation could distinguish these settings. The shifts are alternatives compatible with the selected records. They need not preserve a separate vacuum prescription. No common f across catalogue entries follows.

## A distinguishing experiment

On fresh copies keep the exterior fixed within each comparison and release H–A alone. The other five links supply a possible change of preparation between trials. They do not evolve in the [two-holder experiment](../../SPEC.md#the-local-comparison). One count is one continuing record at each holder from release. Start in the +3 outcome. On repeated copies ask H after one count whether it holds the lower. The calculation gives the following probabilities and generator differences in radians per count.

| Supplied f | Electric change | Mean above minimum | Probability at H |
|---:|---:|---:|---:|
| −108 | −5.916667 | .102481 | .000429 |
| 0 | .083333 | .828169 | .499698 |
| 108 | 6.083333 | 6.183097 | < 2 × 10⁻⁹ |

For the zero and +3 openings the fields are f and f+3. Up to a scalar the isolated generator is

    K = [ −d  −g ]      g = π/4,   d = (2f+3)/72,
        [ −g   d ]      w = √(g²+d²).

Its gap is 2w and the reported probability is p = (g sin(w)/w)². The individual charge variance at H after one count is 9p(1−p). The sum of both charges stays −3 with zero variance. Neither quantity is the generator spread.

* For either sharp opening subtract its mean from K and apply the result to that opening. Only the other component remains, with amplitude −g. Thus the generator standard deviation is g. The two possible mean excesses are w−d and w+d. Their product is g², but either can approach zero when f is unrestricted. A mixture over different fields can add variance of the conditional means.
* On separate **intact** copies each [strict write](../../../reciprocal_seam/electric.py) has the odd joint exchange sign in both collar outcomes. Its mean excess is w+g ≥ π/2. Recording the opening and ignoring the result instead gives the equal mixture with mean excess w. The [joint sign comparison](../../../reciprocal_seam/openwave/row_04/flux_phase.py) distinguishes these preparations. The intact bound cannot be assigned to the recorded sharp result.
* For k disjoint, independently isolated contacts with fixed sharp openings, the k single flips are mutually orthogonal. The sum of the generators therefore has variance k g² and standard deviation √k g. This extension assumes just those active contacts. A shared-face catalogue shape alone selects no such release.

These are predictions for the registered isolated generator. The archive has no later release history. The spread and the excess above a matched minimum are invariant under a constant inventory price and cannot determine an absolute rest energy.

## Replay

The offline check verifies the manifest, electric summary, producer and a pinned 480-byte sample of the six source arrays. The mounted check reads the same rows directly. Append `--full` to hash all six arrays against the manifest, or `--write` to rebuild the receipt from the mounted files.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.field_loop"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_field_loop"
.venv/bin/python -B -W error -m "$p.field_loop" --mounted
~~~
