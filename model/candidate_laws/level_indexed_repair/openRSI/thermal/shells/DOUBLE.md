# Four separate clocks and one optical calibration

**OW-26 and OW-27 · 2a and 2b · bounded Level 202 opening 1486.** Pair two placements of the same purchases. Now 19, 40, 38 and 21 can each count on a single local book. In the second block 38 receives exactly the count that 10 had in the first. At X = 936 with neither purchase moved in the first block, 38 counts 198 then 562. Each endpoint repeats its own count. The four counts give the same relative changes as the [earlier pooled test](README.md), on a different exposure. If these are stationary clocks, one ratio of pulse spacings and one ratio of local sines at the balanced setting predict the **signed ratio of successive changes in release acceleration**. A second spacing comparison fixes the dimensionless strength within the proposed spherical description.

[Acquisition plan for the original blocks](PLAN.md) · [Archive](records.json.gz) · [Exact replay](double.py). The pairing, the optical inversion and the control below are subsequent deductions.

## Counting without pooling

Use the original commands, thresholds 113 and 118, and priorities. Keep command, priority and funding mode fixed in each comparison. A block buys $X+Y=1040$ units, moving H of X from 3 to 21 and K of Y from 10 to 38. Write $z=(X-Y)/1040$. In the second block replace H and K by $X-H$ and $Y-K$ respectively. Clear between blocks. Each observer counts its receipts across the two blocks. Use the announced boundaries or the [independent payer reports](CUTS.md) from an agreed first block, pairing successive blocks in order. The [reports of 8 and 23](README.md#what-the-observers-actually-measured) recover each block's four purchases without the end clocks or any gravity data.

The archived blocks return all eight active stations to their initial balances and next doors. Thus the second block starts with the same inputs to the payment counts. Earlier contacts and delivered marks do not select the next door. A different starting lane can change the order. The [clearance proof](../pulses/ADMISSIONS.md#what-the-observer-receives) fixes totals on each directed link for the same purchases, initial balances and doors. This justifies concatenation for **counts**. The archive holds separate blocks.

For one block the numbers of payments $21\to8$ and $38\to23$ are
$$
 P=78+15z+(3H+K)/8,\qquad Q=78-15z+(H+3K)/8 .
$$
Indeed the two stations each make three issues per turn and receive from 8 or 23 and one another. Thus $3P=156+60z+Q+H$ and $3Q=156-60z+P+K$. Subtracting the respective grants from their issues gives the receipts at 21 and 38. Adding the complementary block gives

| One local counter | Both blocks | At $z=-4/5$ | At zero | At $z=4/5$ |
|---|---:|---:|---:|---:|
| 19 | $312+120z$ | 216 | 312 | 408 |
| 40 | $312-120z$ | 408 | 312 | 216 |
| 38 | $728+40z$ | 696 | 728 | 760 |
| 21 | $728-40z$ | 760 | 728 | 696 |

All **96 complementary pairs** of the 192 archived blocks agree. The balanced pair is a separate calculation. The new archive contains six nonzero mixes. For zero the checker runs the [cyclic doors](../standalone.py) through clearance at $X=Y=520$ with all four placements, both starting lanes and both modes, commands and priorities. No balanced optical observations are supplied.

Why use 38 and 21? With $H=K=0$ alone, P and Q have relative slopes $\pm5/26$, different from those at 19 and 40. Across complementary blocks they total $416\pm160z$ respectively, duplicating the two end slopes. At 8 the other payers are 19 and 3. The former contributes one third of 19's receipts and the latter supplies the balance of 8's receipts, which total three times 19's. All three payer counts thus have the same relative slope at 8. The reflected calculation holds at 23.

## The duration hypothesis and a control

Assign fixed gains $k_i>0$ and durations $k_i\sqrt{N_i}$ to **whole complementary exposures** with the counts above. Test this on a common stationary interval with calibrated cuts or as the mean over repetitions of this fixed protocol with negligible end corrections. No square root of an accumulated book is a general additive clock. In particular the duration law here applies neither to the halves separately nor to arbitrary mixtures of blocks. Its gains require their own calibration.

Assume fixed areal radii, a static spherical vacuum band with the same cosmological term across settings, and one constant mass per whole exposure. A funded reader in the band needs a justified limit in which its operation leaves that exterior unchanged. Any source attributed to the grants must be identified and located independently. Use light speed one. In units $R=r_{19}$ put $y_i=r_i/R$, $m=M/R$ and $\lambda=\Lambda R^2/3$. Test
$$
 k_i^2 N_i(z)=D(z)^2 F_i(z)^2,\qquad
 F_i(z)^2=1-2m(z)/y_i-\lambda y_i^2>0 .
$$
The common normalization D may vary freely. The [rank test](README.md#a-test-of-the-clocks) now uses individual local counts. Its distinct slopes again exclude all other common positive powers in that family.

**Change the composition.** Repeat the unshifted block twice. The end counts, total size and X,Y purchases are unchanged. At $z=4/5$ observer 38 now counts **396** instead of **760**. The independent responses at the ends fix $D^2$ and $D^2m$ uniquely, so the same duration law cannot include both protocols with unchanged station gains and radii. This is a control on extending the hypothesis. A count comparison alone supplies no elapsed time.

## Predicting a release from the balanced setting

Put $a=5/13$ and $e=4/5$. The relative slopes $a_i$ at 19, 40, 38, 21 are $a,-a,a/7,-a/7$. The two end rows are independent across mixes. The static equations therefore give
$$
 D^2=D(0)^2(1+Bz),\qquad m=m_0+Lz/(1+Bz),\qquad
 y_i F_i(0)^2=2L/(B-a_i).
$$
Indeed the two rows solve linearly for $D^2$ and $D^2m$, each affine in z. Substitution gives the third identity. Distinct slopes imply $L\ne0$, so positivity gives $a<|B|<1/e$.

At zero send two identified pulses between 19 and 40 on the same free stationary path with stable delays. Compare their spacings in matched proper units. Use the **40 over 19** ratio n regardless of which station sends. On one nonradial ray record $s=\sin\theta_{40}/\sin\theta_{19}$ relative to calibrated radial directions. Require geodesic transfer with the same conserved energy and angular momentum between endpoints. The [optical identities](../../../experiments/tidal_shape/ONE_RAY.md#what-the-three-observers-report) give $n=F_{40}/F_{19}$ and $y_{40}=n/s$. Hence
$$
 d=n^3/s=\frac{B-a}{B+a},\qquad B=a\frac{1+d}{1-d}.
$$
**Reject the common fit if $9/17\le d\le17/9$.** Outside that interval this test alone still leaves other consistency checks.

Release a free probe from rest locally on separate trials. Use the signed inward areal acceleration $g_i=-d^2r/d\tau^2$ on the probe's proper clock at release. The [static law](../../../experiments/tidal_shape/WEAK.md#first-test-the-radial-law) gives $R g_i=m/y_i^2-\lambda y_i$. Without any release in the calibration,
$$
 \boxed{\frac{g_i(0)-g_i(-e)}{g_i(e)-g_i(0)}
 =\frac{1+eB}{1-eB}},\qquad
 \frac{\Delta g_{19}}{\Delta g_{40}}=(n/s)^2
$$
for the same two distinct mixes in the second ratio. The first ratio exceeds $17/9$ when $d<9/17$ and is below $9/17$ when $d>17/9$. The two [synthetic controls](README.md#two-accounts-of-the-same-clocks) give $33/17$ and $47/23$ respectively. The optical calibration also predicts both $n(z)/n$ and $s(z)/s$ equal to $\sqrt{(1-az)/(1+az)}$ on subsequent stationary paths.

## What one additional clock ratio buys

Measure $u=F_{38}(0)/F_{19}(0)$ by the same pulse-spacing procedure. Then
$$
 y_{38}=\frac{B-a}{(B-a/7)u^2},\qquad
 y_i=2m_0+\lambda y_i^3+\frac{2L}{B-a_i}
 \quad(i=19,40,38).
$$
Solve these three linear equations for $m_0,\lambda,L$. Equal radii at distinct slopes fail the fit. A consistent solution at three distinct radii is unique. Otherwise the column $1/(B-a_i)$ would be affine in $y_i^3$, forcing $y_i$ itself affine in $y_i^3$ at three distinct positive points, contrary to strict concavity. Check positivity throughout the required band, the source restrictions and availability of the specified rays independently. With finite precision retain the entire set of compatible readings before predicting a release. Small denominators can prevent a useful estimate.

This predicts $R g_i$ at the three stations without fitting any release. An independent length scale is needed for dimensional acceleration. This is a metric comparison. Inferring a mass parameter from clocks and angles does not price grants in inertial units or establish Newton's constant. The [independent source test](../../../experiments/tidal_shape/WEAK.md#first-test-the-radial-law) remains essential for OW-26.

The [two-trial test](OPTICS.md) also bounds local radar acceleration and launch angle when no balanced calibration is available.

Run **python3 -IBS double.py**. The checker verifies the count comparisons and inverts exact synthetic optical data for the two controls.
