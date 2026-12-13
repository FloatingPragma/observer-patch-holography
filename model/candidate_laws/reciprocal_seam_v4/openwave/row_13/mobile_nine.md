# Can nine occupied places move and keep three charge tags?

**Yes, on a path with one vacancy.** In two actual readings one contact apart the middle occupied place moves one link and all three groups return the same charges and exchange signs. At any sweep the joint probability exceeds **.0256 per direction**, counting every attempt. On separate undisturbed releases the central charge stays positive and the two-link shell negative at either centre. The duration price stays below that of two independent neutral fragments.

[Recorded probabilities](mobile_nine.json) · [Native visits](mobile_nine.py) · [Checks](test_mobile_nine.py) · [Two source lines](steady_pair.md)

## A neutral nine with a mobile vacancy

Use the ten path holders from 1557806147 to 1557806862 on Level 202 radius 7,904. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the wiring. This simulated follow-up keeps zero exterior, all electric writes, parked faces and the [registered release](../../SPEC.md#the-local-comparison). Match the holders' continuing counts, including waits. Number seats 0 to 9 along the guide. The four contact lists by left endpoint are A (6,2), B (7,1,5), C (4,8,0) and D (3).

Prepare six positive colours, two lowers L, one upper U and **one empty seat**. Each colour reads +1, L reads −3 and U and vacancy read zero in thirds of e. On each of the [two lowest lines](steady_pair.md#selecting-and-checking-the-two-lines) replace the two uppers by the normalized sum of U then vacancy and vacancy then U at their original places. This describes a supplied preparation with nine members throughout. The [eleven-seat experiment](spare_rank.md) instead added a site to ten occupied ones. Its failure to preserve the old sign guarantee still stands.

This substitution is an isometry. Each electric write and wait is unchanged. Each exchange either transports a neutral label, leaves the neutral slots alone or swaps U and vacancy in their even sum. Thus each swap, each visit generator and its exponential intertwine exactly with the original ten. This transfers the two lines, their duration readings and the probabilities of the three positive-rank signs. The [calculation](mobile_nine.py) also releases the full 2,520 layouts times five colour amplitudes, with actual vacancy exchanges. An early record of which neutral label is absent would destroy the required superposition.

## What the observers can repeat

The fifth occupied seat is the centre. It is 4 or 5, also the nearest seat to the mean of the nine occupied addresses. Distinguish vacancy from U by occupancy. In occupied order, divide into three consecutive triples. Ask whether each contains two positives and one weak member (B in the frequency comparison). Their charges in thirds are a permutation of (+2,−1,−1). Also require the two positives of each triple to give an even sign under exchange (T). These joint sign tests require a shared colour chart. The charges and positions do not require recording colour names.

On one set of trials, **immediately before C**, record the centre, T and the order of the three charges on success. Preserve the other alternatives within each outcome. After C ask again. In any centre change, the vacancy must have exchanged with the occupied middle seat across link 4. The occupied ranks of these reports stay in order. The other simultaneous exchanges 0 and 8 then act inside the outer triples. They leave each triple's charge unchanged. Exchanging two positives there acts on the very pair being tested. Exchanging a weak member with a positive preserves their positive order. The electric factors cannot distinguish the two positive colour orders. Thus the same ordered T answer is certain **given a crossing from a recorded T**. The centre carries the same charge across the link as well.

* At every sweep and on every input in the two lines the joint rate per direction exceeds .0256. Each of the three possible charge orders contributes over .00031 separately. Scoring centre charge in e on successful crossings and zero on every miss gives over .0029 per direction.
* The check propagates each recorded branch with no projection back onto the two lines. Independently, on incident layouts with the vacancy at the destination, the exchange probability is (g sin ω / ω)² where g = π/4, ω² = g² + [(F₄²−F₄′²)/216]² and F₄′ is the updated cut. Weighting each allowed incident report by this probability reproduces the joint rates and centre scores. Withholding only exchange 4 while retaining its electric wait gives zero crossings.

This compares two records. One member moves between the central seats. It establishes neither a rigid displacement of all nine members nor an uninterrupted history of individually named constituents.

## Motion without the first record

On fresh copies stop only once. The table gives joint frequencies for the equal sum with relative phase i at launch. All settings and stops here were chosen after examining the modes.

| Sweeps from launch | Centre at 5 | T and centre at 4 | T and centre at 5 |
|---:|---:|---:|---:|
| 0 | .321617 | .391240 | .169100 |
| 14 | .684307 | .161421 | .402381 |
| 27 | .320727 | .391823 | .168518 |

**Every 27 consecutive sweep boundaries** contain a stop favouring 4 and a stop favouring 5, for any initial relative phase at equal amplitudes. At each such stop the favoured centre has probability above .670 and its joint T rate beats the opposite joint T rate by over .211. Erasing the relative phase by an equal incoherent mixture gives a stationary difference below .006 in magnitude at these boundaries.

To see why, take the [measured phase advance](steady_pair.json) from the two bypass ports. Its difference δ lies between 2π/27 and .234 radians per sweep. The largest gap between 27 consecutive points on the circle is at most δ. Some stop is within .117 of each of the two target phases ±π/2. For each score matrix M, at a phase within .117 of the target put c = ±i M₁₂, choosing the corresponding sign. The score is at least tr(M)/2 + Re(c)(1−.117²/2) − |Im(c)| .117 since Re(c) is positive here. The [checks](test_mobile_nine.py) use the same target for both inequalities. This is a recurrent shift in relative position on a short guide. It gives no drift speed in metres per second.

## Which tags and charge profile persist?

For every coherent input or mixture of the two lines at **every count**, T occurs above .547. Above .105 of all releases give T with the vacancy immediately between the two positives of one tagged pair. For each centre separately, retain all attempts and give zero score on the other centre.

| Reading per original release | Bound for each centre |
|---|---:|
| T | > .158 |
| T minus half the charge-layout frequency B | > .061 |
| Charge at the centre in e | > .025 |
| Total charge two actual links either side in e | < −.036 |
| Centre charge with a T requirement | > .013 |
| Two-link charge with a T requirement | < −.009 |

Measure charges by the difference of consecutive electric readings. A vacancy contributes zero. There is no conditioning on T in the first two charge tests. These signs concern the stated shell, with zero total charge on each layout. They do not assert a negative charge at every radius.

For a control, keep every layout frequency and choose two alternating colour determinants in each layout. The same unconditional charge profile can pass. The three signs pass with probability zero for the rank-ordered partition and at most one half for **any** classical partition choice by the [determinant comparison](collective.md). Thus neither centre can give a positive excess. This bound permits mixtures and amplitudes across layouts with one partition per layout. It does not cover superposed partitions within a layout.

## Price below independent neutral divisions

On fresh releases use the [visit meter](steady_pair.md#what-the-holders-do), in generator units per four counts starting at A. Sum the squared electric readings divided by 108 and π/2 times each active odd frequency. For any input in these two lines the one-sweep mean stays below **3.093**. The conserved stationary comparison, the [long-run mean over free sweeps](steady_floor.md), stays below **3.069**. Both bounds follow by the isometry. The same alignment and supplied selection of lines are essential.

Independently withhold one exchange throughout and keep its electric wait. Each neutral fragment has three positives in an alternating determinant, one lower and its share of U and vacancy. The three possible cuts give these minima.

| Cut by seat counts | One sweep | Stationary |
|---|---:|---:|
| 4 + 6 | 3.489783 | 4.284052 |
| 5 + 5 | 3.265864 | 4.105034 |
| 6 + 4 | 3.458786 | 4.284052 |

The test exponentiates each half's matching generators with swap −1 between two positives. It allows **both** orders of U and vacancy, including odd superpositions, and either allocation at 5 + 5. Minimize the summed visit operator directly for the one-sweep reading. For the stationary comparison take the smallest diagonal on exact sweep lines. The minimum resolved half chord exceeds .00068. The two readings add across the cut even for entangled inputs since every finite mean is additive. Coherent allocations at the same cut cannot change the bounds because no operation connects the inventory blocks. With 10⁻⁵ numerical allowance per half, the respective floors exceed **3.265** and **4.105**. The separated comparison changes which exchanges are enabled. The gap bounds these calibrated means, with no equality to the work needed to open the link.

With **all** exchanges active, the [earlier split test](steady_pair.md#why-the-bounds-have-no-last-sweep) transfers as well. Projecting onto both alternating triples in rank order ignores U versus vacancy, so its compression to the two lines is unchanged. Its maximum probability is below .0222. Equivalently a coherent projection onto those two lines at the correct offset passes an input entirely in that split subspace at any specified earlier count with probability below .0222, even if it can reassemble. This comparison requires a supplied whole-guide receiver. It does not assign unrecorded paths.

## Precision and scope

The [receipt](mobile_nine.json) stores scores in billionths. Use the two individual columns, their normalized sum and the sum with phase i in that order. For scores a,b,x,y the compressed matrix has diagonal a,b and upper entry x−(a+b)/2 − i[y−(a+b)/2]. Every sweep preserves this two-dimensional space. The four offsets bound all stops without extrapolating rounded phases. Use the [source calibration](steady_pair.md#selecting-and-checking-the-two-lines) and allow 3 × 10⁻⁶ total error per unit score, twice that for the two-seat shell, giving matrix errors at most 12 × 10⁻⁶ and 24 × 10⁻⁶. Sum errors for combined scores. The phase-gap check allows 10⁻⁶ radians. These are numerical and experimental precision requirements. The simulations establish no spontaneous preparation, assigned neutron mass or unique particle species.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mobile_nine"
~~~
