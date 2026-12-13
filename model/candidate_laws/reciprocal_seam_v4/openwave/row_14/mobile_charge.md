# Comparing nine mobile charges with the same ten contacts

## Design

Use [the ten-holder preparation with a vacancy](../row_13/mobile_nine.md) and the next enrolled holder on the left, 1557806145 on the [twelve-holder path](../row_13/escape.md). The [duration comparison](../row_13/steady_floor.md) on the neutral preparation and [the two held nine costs](../row_15/nine_meter.md) are known. Compare the **two lowest stationary duration readings** on each ten-holder guide in the sector symmetric between vacancy and neutral upper. One remote holder keeps an upper for N and a lower for P. Keep its electric wait, as on the nine-holder comparison. This fixes total stocks to six colours, two uppers, two lowers and a vacancy, for either preparation. Price every link with one conversion, including the compensator. Also report the result if its link is left out, without choosing the convention by the sign of the answer.

Test both charge assignments for the same three signs, the signed profile around the occupied median and transmission across the middle contact. Use all directions in the two-line preparation. A missing signed contrast, failure to transport or the wrong total ordering counts against that reading. A duration difference can include the companion and its field. Testing this dependence and the two charges together bears on [rows 13 to 15](https://github.com/openwave-labs/openwave/blob/a756792f00ef7bb26ac769a8758557d12357136e/MODELS.md#L115-L117). The low lines and the held companion are supplied, with these targets known.

## What the observers find

**The neutral nine has a positive centre and a negative intermediate shell at every chosen count. Its outer two shells are positive.** In the mobile preparation the measured duration cost is lower for the neutral nine. In the held preparation the order reverses. Neither comparison supplies an absolute mass.

[All readings](mobile_charge.json) · [Source calculation](mobile_charge.py) · [Checks](test_mobile_charge.py) · [Independent separation](positive_split.md) · [Holding the vacancy](../row_15/other_end.md)

These are simulated releases on the Level 202 path, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the contacts and priorities. The preparation, isolation, charts, matched counts and meters are supplied. The ten active holders from 1557806147 to 1557806862 count their own continuing records including waits. Enrol only their nine internal exchanges when constructing the [calendar](../row_13/steady_pair.md). Repeat A (6,2), B (7,1,5), C (4,8,0), D (3). The parked left link at priority 45 accrues electric cost on every visit and never exchanges. The exterior beyond the eleven is zero and the faces stay parked.

In thirds of e each colour C reads +1, the upper U reads zero and the lower L reads −3. The occupied seats of N carry six C, two L and one U. Those of P carry six C, one L and two U. Each has one vacancy. The companion fixes the left cut to 0 or −3 respectively. The active cuts add the prefix charges to that value. This makes all active N charges sum to zero and P to +1 in units of e on **every attempt**. The total is imposed. The distributions within the nine can fail.

### Which charge appears at which distance?

At a chosen count each holder reports occupancy and the two neighbouring fluxes. Sort the occupied seats and use the fifth as centre, at seat 4 or 5. Do this before using any charge. Divide each right minus left flux by three and add the results at each absolute distance from that centre. Use both sides at the same distance. A vacancy gives zero. All attempts enter each mean, including failures of the separate three-sign test.

| Distance in links | N, mean charge in e | P, mean charge in e |
|---:|---:|---:|
| 0 | .0819 to .1287 | .0825 to .1733 |
| 1 | −.1040 to .0309 | .0533 to .2299 |
| 2 | −.3734 to −.2913 | −.0296 to .1707 |
| 3 | −.1519 to −.0153 | .0987 to .2581 |
| 4 | .1466 to .2598 | .2037 to .4096 |
| 5 | .1356 to .1525 | .1199 to .2308 |

The table encloses every input on the respective two lines, with all four offsets and a .00005 allowance per shell mean. Different inputs can attain the extrema in different rows. A detector resolving the distance-two mean to ±.10 e distinguishes the families by a threshold of −.15 e, chosen after inspection. The two positive outer shells matter. The signed sum of charge times squared distance on N lies between 3.28 and 6.19 e link². At long wavelength the mean cosine response therefore starts **negative**, by expansion about zero spatial frequency. A positive central point balanced solely by negative exterior charges would have the opposite curvature. This is a path comparison with no measured three-dimensional charge radius. A [mixed input](mobile_review.md) tests whether the declared charges alone force the profile.

### Motion and the same three answers

Keep the complete [ordered test T](../row_13/mobile_nine.md) on the nine occupied seats. Each successive triple must have two positives, with their colour exchange sign even. N has one group of charge +2/3 and two of −1/3. P has two of +2/3 and one of −1/3. Retain the place of the minority. These group assignments depend on present ranks. Read the median and the three answers immediately before and after C on the same trial, preserving alternatives within each recorded answer.

| Rate per attempt | N | P |
|---|---:|---:|
| T, at any one count | >.547 | >.284 |
| T with the vacancy between two consecutive positives of one pair | >.105 | >.046 |
| T before C, same three answers after C, centre moves 4 to 5 | >.0256 | >.0157 |
| Same question from 5 to 4 | >.0256 | >.0181 |

For a centre crossing the vacancy and the fifth occupied member must exchange. No other member passes it. The simultaneous outer exchanges stay inside their respective triples and preserve the signs. The [local check](../row_13/mobile_nine.py) prices the shifted flux using the measured incoming cut and the transported charge. With contact 4 omitted, no crossing succeeds. On each side separately the P rate for T exceeds half the rate for the charge layout alone by more than .0308, which excludes classical choices of two colour determinants even when the layout is known. The comparison permits coherent recoupling. One crossing is a one-link movement of the median. It gives no evidence of rigid translation of all nine.

## A four-visit separation test on the same process

Read the [duration comparison](../row_13/steady_floor.md) on fresh copies. Over four successive counts add each pre-visit squared electric reading divided by 108 and each active odd exchange probability times π/2. Call this sum D in radians per four counts. Use separate trials for incompatible settings. The receipt gives individual mean squares and odd rates for eight counts. No position measurement interrupts these trials. The following numbers exclude the constant parked link on both sides within each preparation.

| Reading | N | P |
|---|---:|---:|
| Stationary costs of the two lines | 3.006056, 3.068161 | 3.123962, 3.204911 |
| Any four consecutive counts on those lines, any superposition or mixture | 2.977 to 3.097 | 3.069 to 3.260 |
| Two rank-ordered determinants at the start, **all contacts on** | >3.4999 | >3.4999 |
| [Independent N divisions](../row_13/mobile_nine.md) or [independent P divisions](positive_split.md), four counts starting at A | >3.265 | >3.302 |

In the third test keep the same interactions as the mobile nine. In every layout impose the alternating colour tensor on the first three positive ranks and another on the last three. Include every location of the vacancy and every allowed order of weak labels, even outside the symmetric sector. Let B insert that normalized colour tensor in each of the 2,520 layouts. For any starting offset let Hⱼ be the active generator at visit j and Uⱼ the prefix ending immediately before it. The detector on a completely divided input has matrix

    K = Σⱼ (Uⱼ B)† Hⱼ (Uⱼ B).

For both charge assignments and all four starting offsets, the calculation factors K−3.5I as LL† with Frobenius residual below 10⁻⁸. Assume additional matrix assembly and arithmetic error below .00009 in operator norm. This proves the third bound even for coherent superpositions and mixtures of these divisions. At every stopping count the same detector on either prepared two-line family costs less. A complete free conversion to this class would force incompatible future readings. This rules out complete conversion on the guide. A terminal projection can give a split answer. The cost comparison neither includes the work needed to disconnect a link nor rules out every possible decay.

### Which ordering survives the reference?

Include the parked link on every trial. It adds zero on N and 4 × 9/108 = 1/3 on P. **Every** four-count mean on N then lies below every such mean on P. Dropping the link leaves the stationary ordering intact but allows overlap of one-sweep intervals. The [nine holders without the mobile vacancy](../row_15/nine_meter.md) give the opposite stationary order even with the [companion on the left](../row_15/other_end.md). Opening a vacancy on the held input preserves that ordering through the measured window. Selecting the lowest mobile lines changes the preparation. This sensitivity precludes an inference of a neutron and proton mass ordering from the duration meter.

## Verification of the finite comparison

On P combine the two uppers and vacancy into the equal coherent sum of the three possible neutral-slot assignments. A neutral exchange permutes the three terms, and every other exchange transports the slots and leaves their weights equal. The writes depend only on charge. This is an isometry for every gate and generator. Thus 840 compressed layouts times the five-dimensional [signed colour space](../row_13/escape.py) suffice to locate the lines. The N analogue uses the [two-slot lift](../row_13/mobile_nine.md). The physical measurements and the split test use all 12,600 coordinates for each charge class.

The [alternating change of calendar](../transfer/calendar.md) provides numerical trial columns. Check each against the native product. Use the [stationary calculation's residual argument](../row_13/steady_floor.md#counting-the-lines-and-numerical-scope) with a 1.1 × 10⁻¹⁰ assembly allowance. The 4,200 trial phases have minimum chord above .00003. Every normalized residual plus allowance divided by its nearest chord is below .001, and below 3 × 10⁻⁷ for the two selected columns. The disjoint disks exhaust the spectrum. Up to phase the column errors are bounded by √2 times those ratios divided by .999. The norm of D is below 27 by bounding all nine squared cuts by 36 and all nine active odd probabilities by one. Subtracting 80 times each ratio and 10⁻⁸ from the other costs leaves all above 3.218. This selects the two lowest stationary costs in the stated sector. It does not select that sector in a settlement.

Measure the two columns and their normalized sums with relative phases 1 and i. If a,b,c,d are these four means then the off-diagonal entry is c−(a+b)/2−i[d−(a+b)/2]. The two eigenvalues bound every mixture. A complete sweep changes the two coefficients by unit phases. Four offsets therefore suffice for every stop. The numerical checks use .0001 on duration bounds and the [two-line calibration](../row_13/mobile_nine.md#precision-and-scope) for individual tag rates. The reported accuracy assumes the exact gate law and calibrated measurements on arbitrarily many fresh trials.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -W error -m "$p.mobile_charge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mobile_charge"
~~~
