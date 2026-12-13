# Can two neighbours rule out a recent split?

**Yes.** Holders **1557806850 and 1557806862** each report their colour in the same calibrated chart. Count a hit if both reports are positive labels and the colours agree. A neutral division into two colour determinants within the last seven counts makes a hit impossible when the readers stop just after matching A. On the [two low lines](steady_pair.md) every input gives a hit with probability above **.1562** at every count. No coherent terminal comparison of the guide is needed.

[Terminal rates and limits](steady_end.json) · [Replay](steady_end.py) · [Integer colour check and controls](test_steady_end.py)

Use the same ten occupied holders from 1557806147 to 1557806862 with four continuing records per sweep, parked faces, zero exterior and retained writes. The simulated preparation uses Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The observers stop separate copies once. All misses count.

## Seven counts by inspection

Number the holders 0 through 9. Work backwards from seats 8 and 9 at a count 4m + 1. The previous visits in reverse order are A, D, C, B, A, D, C. Every exchange either preserves the labels or swaps them with the matching write.

* Through three visits the two reports could come only from seats 8 and 9.
* Through four visits the possible seats are 7 through 9.
* Through seven visits they are 6 through 9.

In any neutral division after 4, 5 or 6 holders, seats 6 through 9 belong to the right fragment. Its three positive labels all differ in a common colour chart, by the antisymmetric determinant. No allowed permutation can deliver a hit. The zero applies separately to every term, hence also to coherent combinations of the cuts. Electric phases cannot create a term outside this support. Even if the two determinants are assigned by positive rank alone, without a neutral dividing cut, the last three seats contain positives of the right determinant only. That version gives the exact exclusion through four counts.

## How often do the two low lines agree?

Restrict to layouts with two positives at the end. Write E for their even exchange projector, extended by zero whenever either end label is nonpositive. On the signed colour sector a common-chart equality test has probability **half** the expectation of E. The six-colour tensor is a linear combination of products of two alternating triples. Rotating the colour basis on every rank changes each product by the same determinant phase. Motion preserves this property. In the pair's symmetric space all three equal-colour outcomes thus have the same probability p and all three normalized symmetric unequal-colour outcomes the same probability q. Distinct colour multisets have no cross terms by invariance under common diagonal phases. Rotating the first basis label to the normalized sum of the first two gives p = p/2 + q/2. Thus the symmetric test counts 6p and equality counts 3p. The [test](test_steady_end.py) also checks the matrix identity using integer coefficients for all ten determinant pairings on the 90 colour words.

Compress this effect to the two columns at each of the four stops. The four input readings use the [same reconstruction and uncertainty](steady_pair.md#why-the-bounds-have-no-last-sweep), including 3 × 10⁻⁶ absolute error per probability. All minima exceed .1562. If one holder silently cycles the names by one, the new agreement probability is half the original probability of **unequal** positive labels. It drops below .149 on these columns. On a fresh split with both end labels positive the same chart error changes zero to **one half**. The chart alignment is essential.

## How far back does the reading discriminate?

For a terminal stop after A, let Y propagate a split input forward for the indicated number of counts. For each allowed layout put the product of alternating triples in a column of B. For the hit effect, the largest absolute row sum of B† Y† E Y B / 2 bounds every probability, including those on coherent inputs and mixtures. The [receipt](steady_end.json) gives those row sums by lag, starting at zero. Allow 10⁻⁵ operator error on each computed compression.

| Earlier alternative | Number of layouts | Lag through | Maximum hit probability |
|---|---:|---:|---:|
| Neutral cut, arbitrary coherent positions | 720 | 11 | < .061 |
| Two determinants by rank, unrestricted positions | 1,260 | 8 | < .0835 |

At lag 12 the **single neutral 6 + 4 split** C L U C U C | L C C C gives .16459. Here C denotes a positive rank in the appropriate alternating triple, L a lower and U an upper. This rate lies inside the range of the low preparations. The counterexample keeps the same visits and chart.

These are comparisons with definite earlier preparations followed by the unmodified joined release. The bounds also cover a classical mixture of such times in the window. A hit does not assign a trajectory to an unmeasured superposition. For an earlier split at unrestricted delay the [full two-line projection](steady_pair.md#why-the-bounds-have-no-last-sweep) has more discriminatory power.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_end"
~~~
