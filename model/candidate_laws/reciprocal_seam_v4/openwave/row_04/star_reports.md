# Which star report should the observers request first?

**Check 4→8 first.** The [three-link test](star_gap.md) still needs three answers in the worst case. On the calculated release distribution the best order uses **1.374646891946 lookups on average**. Even pooling every possible pair of links on separate launches can lose the information needed to estimate the event rate if the launch weights are unknown.

[Exact support check and order search](test_star_reports.py) · [Original probabilities](star_gap.json)

## 2a · A short comparison of retained reports

Use the same Level 1 simulated follow-up, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. At count three after the matched release retain the seven signed electric readings in thirds. The target is an isolated lower and a connected positive triple. Stop on the first mismatch and count that launch as a miss.

| Request | Required answer | Probability of needing this lookup |
|---|---:|---:|
| 4→8 | +3 | 1 |
| 0→4 | +3 | .249781048034 |
| 12→16 | 0 | .124865843912 |

Checking 4→7 for zero in the second step gives the same cost. The pass probability remains .062433387498. Observer 4 can also combine the first two readings locally into one yes or no, requesting the remaining bit from 12 only on yes. That counts 1.124865843912 mean bit lookups after local aggregation. It still uses the underlying link instruments.

The [check](test_star_reports.py) finds 24 reachable flux vectors, each with probability above .031. Exactly one passes. After a mismatch every possible continuation fails. Every answer short of a mismatch is fixed by the passing vector, so an optimal deterministic lookup policy can follow a single ordering until it rules out every failure or every success. Repeating a request cannot help. Randomizing orders averages their costs. The test checks all 7! orders using the simulated weights, comparing means within 10⁻¹⁴. The optimum assumes exact stored readings, unit cost per signed link lookup and no prior information on that launch. It measures neither acquisition cost nor communication time.

## Why pair statistics can miss the change

In priority order 12→16, 4→7, 0→4, 0→16, 0→3, 4→8, 1→3 the reachable set includes all eight rows

    (a, −b, 3−b, −1, −1, 3c, 0),     a,b,c ∈ {0,1}.

Only 001 passes. Compare two synthetic distributions uniform on even and odd parity respectively. Each pair of links depends on at most two bits. Their joint distribution agrees exactly between the two ensembles, yet the pass rates are zero and 1/4. The test checks all 21 pairs as integer histograms. Even keeping the full support works. From the registered output weights add .01 to each odd row and subtract .01 from each even row. All weights stay positive, every pair law stays unchanged and the pass rate rises by .01.

These reweightings test inference from records under unrestricted probabilities on the observed support. They are not two alternative releases of the fixed preparation. The [independent contact calculation](star_gap.md) predicts the rate given that preparation. Inferring a rate without the preparation weights and classifying a particular launch are separate tasks. The parity argument covers signed link reports, with no additional coherent detector.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_star_reports"
~~~
