# One calibration predicts arrivals and separations on other guides

**The signed order test at 1557806851 and 1557806850 predicts a connected triple across a vacancy on the Level 1 star with probability .062433357 to .062433418.** The three signed link reports give .062433387498. The same calibration predicts how often an upper arrives with a vacancy behind it on the two opened Level 202 preparations.

[Calculation](price_transfer.py) · [Receipt](price_transfer.json) · [Precision checks](test_price_transfer.py) · [Independent propagation](test_price_transfer_paths.py)

## 2a · One pair sets the parameters

Use the [two-price comparison](turn_scale.md) on unshifted lottery A. Use only the tag frequencies and flips at d=−3,5 and the signed exchange reading at −3. Carry forward its common positive g and r=χ/g intervals including the finite search range and 10⁻⁸ calibration errors. Predict, for any change d of the squared cut,

    h_d² = 1 + d²r²/4,       p_d = sin²(g h_d)/h_d².

Use interval endpoints on the first folded branch for every d below. A negative d gives the same transfer probability. The sign information in the calibration comes from the exchange measurement. There is no per-guide adjustment. Assume the same local generator on all the indicated contacts including waiting electric phases. The arrival probabilities alone cannot check a common phase or the sign of χ. These are transfer checks between calculated experiments using the registered rates. The targets were already known when designing the comparison and were withheld from the inversion.

| Comparison | Predicted interval | Calculated frequency |
|---|---:|---:|
| Star, connected separation | .062433357–.062433418 | .062433387498 |
| N, arrival / feeder | .124999026–.124999110 | .124999068 |
| P, arrival / feeder | .124976657–.124976742 | .124976700 |
| N, isolated / arrival | .750003673–.750003784 | .750003728 to .750003729 |
| P, isolated / arrival | .750093135–.750093252 | .750093193 |

### Three links read at count three

Use [the star](../row_04/star_gap.md) on Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. At continuing count three compare 12→16, 0→4 and 4→8 against 0,3,3. The two initial stays and the two specified transfers give (1−p₁)² p₈ p₉. With equal half probabilities the prediction would be 1/16. An error below .00003 per event frequency distinguishes these intervals. The separation retains nonzero electric readings across the gap.

### The opened nine

Use [two new vacancies](../row_13/open_tail.md) on the Level 202 radius 7,904 guide. Both it and the calibration use release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep every attempt. On fresh copies measure f, the joint frequency of a successful initial tag and upper at site 3 after B. At count nine observer 1557806156 asks whether an upper arrived after successful tagging. Call the joint frequency A. Also ask whether 1557806145 sees a vacancy, giving joint frequency I. Sum over all remaining answers without a final tag constraint.

With entering cut e=0 on N or −3 on P, set p=p_(2e+1). On the first route the positive stays then the upper crosses it and two vacancies. On the second the positive moves one place then stays, while the upper crosses a vacancy, that positive, and a vacancy. Moving the positive two places lets the upper arrive against it but leaves a positive behind. The [distinct remaining outputs](../row_13/open_tail.md#1--the-first-arrival-is-predictable) give

    I/f = p₀²[(1−p)p + p²(1−p)],       (A−I)/f = p₀²p³,
    A/f = p₀²p,                       I/A = 1−p².

Here f and A are positive on all eight probes. The ratios eliminate their unknown preparation weights. The magnitude 5 repeats a calibration magnitude in a new sequence. The magnitudes 1, 8 and 9 are new. The [direct generator check](test_price_transfer_paths.py) varies both coefficients. Recalibrate the feeder for each preparation and rule.

For the ratio control assume error ≤10⁻⁹ per joint frequency including rounding. A nominal ratio v with denominator D shifts by at most 10⁻⁹(1+v)/(D−10⁻⁹). The smallest D exceeds .00199. The tests compare both allowances with a reader that gives every passage probability 1/2, hence A/f=1/8 and I/A=3/4. This is a finer numerical comparison than the original gap detection. No archive repetition count is assumed.

### A colour control without an electric change

[The Level 4 delivery](../row_26/letter_cost.md) tests the same g using a coherent sum of paths. The same interval puts the third return below 1.64×10⁻¹⁴ while requiring almost equal first outcomes. These preparations check the contact angle per count. They supply neither an absolute energy nor a change of interaction with independently measured momentum. Predicting the physical onset of such a change remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$m.price_transfer"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_price_transfer" "$m.test_price_transfer_paths"
~~~
