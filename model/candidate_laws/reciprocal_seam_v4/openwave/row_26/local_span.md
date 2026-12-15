# Which holders see a transverse span nearby?

**At Level 4, 252 of 5,113 holders see a span above half a mixed bridge within one hop.** Two hops raise the count to 754. These are transverse projections in the [common chart](slab.md). A projection on one axis alone cannot establish three independent local directions.

## 2a · Local comparison after the shared survey

Use the four components of observer 0 in [the registered release](../../../reciprocal_seam/runs/manifest.json), `20261203-electric-seams-v1`, seed 2026120113. The [survey](slab.py) checks the index and each archive hash. Its simulated signed colour comparisons use the [8 minus 9 pilot](port_bearing.md), with b=√((1−1/√5)/2). Each holder i compares the highest and lowest corrected heights z among all holders reachable by at most r enrolled links, including itself. Call that difference sᵢ(r). This requires the shared loop correction. The final comparison is local.

The threshold b/4 ≈ .13143 is half the b/2 reading on the 291–290 bridge. At Level 2 the one-hop spans of 291 and 290 both equal b/2. Those of 152 and 288 on the same [five-holder path](five_chart.md) vanish. The bridge readings are unchanged by the loop correction. In contrast, the Level 4 holders 655, 1722, 2362 and 3441 exceed the threshold within one hop although all incident **raw** transverse readings vanish.

| Level | Holders | Above threshold, 1 hop | Above threshold, 2 hops | RMS span, 1 hop | RMS span, 2 hops |
|---|---:|---:|---:|---:|---:|
| 1 | 80 | 23 | 57 | .17131 | .27723 |
| 2 | 317 | 48 | 119 | .10034 | .16131 |
| 3 | 1,278 | 104 | 263 | .07138 | .12103 |
| 4 | 5,113 | 252 | 754 | .05484 | .08787 |

The [test](test_local_span.py) propagates the survey's integer residual bound through maxima, minima and sums of squares. Every span lies more than .0001 from the threshold. Additional errors below .00005 per corrected height preserve all counts at fixed calibration. This is a precision requirement on recovered heights.

## 1 · A bound independent of the graph's spectral gap

Write N for the population, M for the number of mixed links and B for signed incidence. Equal link weights give an orthogonal projection of the raw readings onto gradients. Hence ‖Bz‖² ≤ M b²/4. For integer r≥1 and degree at most three,

    (1/N) Σᵢ sᵢ(r)² ≤ 4r(2ʳ−1) (b²/4) M/N.

Choose a shortest-path tree for each centre out to radius r. The tree path joining its two extreme heights has at most 2r links. Cauchy's inequality bounds sᵢ² by 2r times the sum of squared increments on the tree. For one fixed link in a tree, its nearer endpoint reaches the centre in at most r−1 steps without using that link. There are at most two choices per step. Either endpoint can be nearer, giving at most 2(2ʳ−1) possible centres. Sum over links.

**2b · Scope.** If M/N tends to zero, then at fixed r the fraction above any fixed positive span tends to zero in these units. This follows by dividing the bound by the squared threshold. Even the smallest local principal RMS width is bounded by sᵢ/2, by comparison with the midplane of the slab. The four populations do not prove the asymptotic premise. A radius in hops requires a separate calibration to represent a fixed proper range across levels.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_local_span.py
~~~
