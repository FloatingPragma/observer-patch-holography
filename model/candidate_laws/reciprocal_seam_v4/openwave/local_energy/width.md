# How many more seams can remove an independent neighbour?

**Exactly three additional seam pairs are needed on this chart.** Start with 10–11 and 10–13. Supply both local field readings on each of 14–17, 34–35 and 74–75. The last three can be anywhere on the chart in this test. The unique alternative of the same size replaces 14–17 by 17–29, which has the same transverse direction.

[Survey](width.py) · [Counts and exact relations](width.json) · [Independent checks](test_width.py) · [Local conservation theorem](PATCH.md)

This is the minimum for losing the theorem’s independent-neighbour hypothesis by adding individual independent seam directions. Each grants the electric reading and the local magnetic contribution to the free step. A single linear combination spread over many seams is outside this count. Losing a hypothesis by itself establishes neither a new interaction nor a means of accessing these distant records during one local count.

## A test with three stops

Use the same Level 1 chart and calibrated [three-stop field comparison](PATCH.md#three-stops-check-the-geometry), seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the geometry. The test predicts signed electric differences on the selected seams from controlled unit comparisons. Each source copy uses one sharp write and its return, compared with idle. Holders match counts 1, 2 and 3 from preparation, one free field step per continuing count. These are follow-up calculations at exact calibration.

In the order (10–11, 10–13, 14–17, 34–35, 74–75), let Z select the indicated seam columns. The three stops give the blocks Gⱼ = Zᵀ Kʲ Z for j = 1, 2, 3. The five local pairs are independent, yet only four new independent neighbour directions remain. The ten-column Gram matrix has rank nine and the following exact null comparison,

    u = (2/15, 2/3, −2/3, 4/15, −2/15)
    v = (0, −1, 1, 0, 0)
    G₁ u + G₂ v = 0,     G₂ u + G₃ v = 0.

Thus the difference of two of the next-step directions is already represented on the five seams, modulo the static kernel. Replacing the final seam by 6–20 restores rank ten. The independent test uses the free recurrence on the actual seam columns and checks both choices of the third seam.

## Exact scope of the search

| Added seams | All selections | Independent additions | After grouping equivalent directions | Independent selections losing a neighbour |
|---:|---:|---:|---:|---:|
| 0 | 1 | 1 | 1 | 0 |
| 1 | 103 | 98 | 72 | 0 |
| 2 | 5,253 | 4,719 | 2,553 | 0 |
| 3 | 176,851 | 148,702 | 59,374 | 2 |

Write K = C diag(1/(9 area)) Cᵀ with signed face incidence C. The patch Gram is the Gram of [D, L D] in the positive area-weighted form, where D = Cᵀ Z and L = Cᵀ C diag(1/(9 area)). Independence is unchanged by the choice of positive inner product. Each nonzero column of D joins two faces with opposite signs. The four bridges give zero. Parallel or reversed columns cannot increase the span. Grouping them leaves 75 directions including the original pair. A set of such columns is independent exactly when its face edges form a forest, by cycle cancellation and successive leaf removal. The test counts all independent raw choices this way.

Multiply L by 976,140 to clear denominators. Compute the ordinary Gram of the resulting integer columns modulo the prime 1,000,003. A nonzero determinant certifies full rank over the rationals. The survey appends each pair of columns by a two-by-two Schur complement, sharing previous pivots between choices. The largest modular inner product before reduction is bounded by 27 times the prime squared, within signed 64-bit range.

A zero modular pivot alone decides nothing. The code checks every such prefix over the rationals. It skips its extensions only when the original seam columns are already dependent. All remaining zero pivots occur at three additions and give the displayed relation in both physical placements. No numerical rank threshold enters the minimum.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.width"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_width"
~~~

Add `--mounted` to the first command for the mounted archive check.
