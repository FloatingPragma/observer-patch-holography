# Can the exchange readings weigh a three-holder region?

**All five link prices can stay constant while the entropy of three holders changes.** On the same registered neutral path, three exchange signs do give the entropy slope if one sign compares the outer holders directly. That last comparison is a test the observers can add. No visit in the release charges for it.

[Guide and frequency calibration](../rest_reference/field_blind.md) · [Predicted reports](bridge_region.json) · [Release](bridge_region.py) · [Exact checks](test_bridge_region.py) · [Gravity premises](../GRAVITY.md#what-would-suffice-for-gravity)

## What to compare

Use Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archive supplies the enrolled contacts and priorities. The following are simulations on prepared copies. Use the path

    index       0     1     2     3     4     5
    holder    288   291   290   481   483   480

Supply one neutral upper, five vacancies, zero internal electric readings and fixed exterior. Each holder counts comparisons including waits from release. A visits 12 and 34. B visits 01, 23 and 45. Repeat AB. Here ij denotes path indices. Every swap writes zero. Each link is a graph bridge traversed in both directions by the same face. The [separate field comparison](../rest_reference/field_blind.md) reads identical face distributions for the same incident field.

On independent copies ending at a chosen count measure upper presence pᵢ or the odd exchange frequency oᵢⱼ between two placements. A sign question includes an empty pair as even. The angular price at a visit is π/2 per odd answer. Holders 288 and 290 can test o₀₂ by a terminal booked swap 12 followed by the sign question on 01. This analyser comes after the chosen stop. No record of the intermediate location is made. The comparison has an independent prediction using just the enrolled pairs.

The region retains the complete three-holder register 288, 291, 290. The upper can be outside (one vacuum outcome) or coherently distributed among the three addresses. The launch draw and the exterior address are discarded. Keep all trials.

## Prepare two stationary changes

Use the [six calibrated sweep lines](../rest_reference/field_blind.json), ordered by increasing phase cost including zero. The reference assigns weights (7,1,1,1,1,1)/12. Add t times either row below. Use t = −1/48, 0 and 1/48. All weights are strictly positive.

    fixed prices       (−2, 0, 1+√7, 0, 1−√7, 0)
    sign control       (−1, 0, 0, 1, 0, 0)

Both mixtures are stationary after each complete sweep. The following frequencies hold also between visits.

| Fixed prices | p₀ = p₂ | p₁ | Each adjacent odd rate | Outer odd rate o₀₂ |
|---|---:|---:|---:|---:|
| −1/48 | .1597222 | .1805556 | .0833333 | .0520833 |
| 0 | .1666667 | .1666667 | .0833333 | .0833333 |
| +1/48 | .1736111 | .1527778 | .0833333 | .1145833 |

The other half has the reflected profile. Since only one pair can be odd in any matching, the **entire joint law of signs within each visit** is fixed. A costs π/12 and B costs π/8 in expectation. Their difference and the sweep mean are fixed too. This permits switching work. It says nothing about a history with repeated intervening measurements.

The control uses the sign mode of holder 288. All six presence rates stay at 1/6. The odd rates on B and on 02 change by t/3. This tests that the visit detector can respond.

## Recover the regional slope from local reports

The reference on the path is I/12 plus half the projector onto the uniform mode. The three-holder register therefore has eigenvalues 1/2 for the vacuum, 1/3 for the uniform internal mode and 1/12 twice for the two remaining directions. For any variation keeping the region's upper probability fixed, the first entropy variation in nats is ln 4 times the increase in total probability on the last two directions. The projector there is two thirds of the sum of the three odd projectors by direct expansion. Hence

    δS = (2 ln 4 / 3) δ(o₀₁ + o₁₂ + o₀₂).

The slopes per t are **ln 4** for fixed prices and **4 ln 4 / 9** for the control. This uses the differential at the reference. The odd rates themselves are affine so the two nonzero settings fix their exact derivatives. An absolute error of .0001 per odd frequency gives less than .0134 nats per t of slope error at an exact reference.

For **any stationary mixture of sweep lines** the third sign obeys

    o₀₂ = o₀₁ + p₀ − 3p₁/2 + p₂/2.

Thus ordinary presence and two adjacent sign questions predict a held comparison across the region. Substituting this formula explicitly identifies the extra signed location dependence required by this entropy reader. The identity need not hold for coherent mixtures of different frequencies.

## Exact verification

Let Oᵢⱼ project onto the normalized difference of placements i and j. A and B have matrices I−(1+i)Σ Oᵢⱼ for their respective matchings. For U = BA the characteristic polynomial is

    (x−1)(x+i)(x²+i x/2−1)(x²+3i x/2−1).

Let Z = O₀₂−O₀₁−diag(2,−3,1,0,0,0)/2. The [exact test](test_bridge_region.py) checks tr(Z Uʲ)=0 for j=0 through 5 and a cyclic first address. The six phases are distinct. Polynomial interpolation therefore gives zero expectation of Z on every line. The same check with Uᵀ = AB gives the other stop.

For the fixed-price variation write J for the six-by-three stack of the identity and its row reversal. The derivative of the launch density is J K Jᵀ / 6 with

    K = [  2       −1−3i    −7+3i ]
        [ −1+3i    −4       −1−3i ]
        [ −7−3i    −1+3i     2    ].

Indeed on the reflection-even sector the derivative is I + 2(U+U†) − 7 times the uniform projector, zero on the odd sector. The even-sector spectrum consists of 1 and the roots of x²+3i x/2−1. Substitution gives precisely the first weight row. A maps the derivative to its complex conjugate, B maps it back. This proves the table at every count. The [native replay](bridge_region.py) uses the registered sector and independently builds the mixtures from the calibrated wave vectors. The tests also differentiate the directly reduced register entropy.

## What this excludes as a source

Consider the [ball comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1128). **Suppose** this register belongs to a fixed proper ball with 291 at its centre, containing these three holders and no others. Allow arbitrary fixed weighting of the five mean visit prices. Add a common nonnegative rest price per upper at its reported position. Assume these are all varying contributions, with no compensating work or redistribution. The visit contribution has zero slope. If wᵢ are the positive ball weights, the rest term contributes a nonnegative price times

    (w₀ − 2w₁ + w₂) / 3 ≤ 0,

because the central weight is maximal. It cannot give the measured positive entropy slope at any positive conversion. The same sign follows for equally spaced collinear addresses from concavity of the quadratic kernel. A per-particle price can evade the test if extra terms or another geometry change that weighting.

At fixed volume, [saturated stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40) would require calibrated area slope −ln 4. A reader using only the unchanged sign tables and common face distribution gives zero. No proper ball or saturation is inferred from the wiring. In particular 288 and 480 are neighbours outside the enrolled path. Visit histories, the controller, the measured outer sign, additional stresses and different regional algebras require their own tests. Neither a value of G nor attraction follows here.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.bridge_region"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bridge_region"
~~~
