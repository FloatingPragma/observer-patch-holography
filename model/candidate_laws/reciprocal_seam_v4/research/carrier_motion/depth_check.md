# Can an independent distance test select depth?

**2b · Shared geometry.** The two endpoint surveys support a common change invisible in the projected centre **on the paired ruler**. The same trit records permit a planar centre and an independent size. A separate first-support measurement fails a rank test for every single hidden coordinate over those centres, even allowing a nonlinear increasing conversion of the two directed arrival counts.

**2a · Measurements.** On radio data the corresponding signed comparison predicts held changes for three arrangements with one calibrated gain per panel direction. Equal-gain predictions frequently fail. The comparison tests a property of records. It supplies no identification of the radio mechanism with Reciprocal Seam v4.

[Receipt](depth_check.json) · [Reader](depth_check.py) · [Tests](test_depth_check.py) · [Algebraic lemmas](DepthCheck.lean)

## The mixed reading

Let \(D\) contain squared reports. For zero-sum row and column contrasts set \(C(r,q)=-r^\top Dq/2\). This cancels arbitrary additive terms at either end. If \(D\) is squared Euclidean range plus those terms, \(C\) is the inner product of the two position changes. If both row contrasts have zero projected change under a rank-two affine map of a three-dimensional position, their changes lie in one common kernel line. For any two columns, the resulting two by two matrix has rank at most one. This holds for arbitrary hidden coordinate values and any fixed positive definite inner product. If the projected plane alone determines positions, the mixed reading is zero.

For a scalar transfer test, calibrate \(g=x^\top y/(x^\top x)\) on the training records. On held records require \(g>0\) and \(\|y-gx\|^2/\|y\|^2<1\). This scale-free criterion compares prediction with zero. It does not require exact equality. It survives positive changes of units in either list with recalibration. The gain can absorb differences of response and attenuation from errors in the input.

## Strict release and changed guide

Use the [native survey](native_echo.md) from A (1597171498) and E (1597171516). The primary source is release 20261203-electric-seams-v1, Level 202 radius 3000, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The archive supplies the guide. The colour preparations, calibrated gains, local feedback, free repetitions and trit samples are simulated follow-ups. Reconstruct the ten names from each home's anonymous counts. Check the unique calibrated steps and the received distances independently at both ends. Keep both guides, including the altered last contact.

Use disjoint rows and two held target changes

\[
 u=AD-BC,\quad v=(AC+BD-AB-CD)/2,\quad p=AE-BE,\quad q=CE-DE.
\]

The equal first and third steps imply equal centres of AD and BC. The two means of centres in \(v\) coincide by counting endpoints. Both conditions hold on the calibrated alphabet of the [survey](native_echo.py). The row standards are disjoint, though they use the same five primary holders and their underlying readings need not be statistically independent.

On the primary guide calibrate \(g\) from \(C(u,p)\) at A to \(C(v,p)\) at E. Reserve \(q\), then transfer unchanged to both columns on the changed guide. Interchange rows and homes in all four combinations. This is a retrospective split of existing reports. On the paired ruler, A reads .400391 and .308062, E reads .174844 and .134558. The first slope is .436682. Over all twelve checks the largest held squared residual relative to zero is below \(1.7\,10^{-6}\). Even after propagating the simultaneous allowances through both calibration and test it stays below .349.

The endpoint error bound \(\eta<.00994\) has failure probability below .001942 on the survey calibration. By the parallelogram law and reverse triangle inequality, combining mean and half-separation preserves that bound. A change with coefficient absolute sum two has error at most \(2\eta\). For measured changes \(U,V\), the product error is at most \(2\eta(\|U\|+\|V\|)+4\eta^2\). The reader evaluates the adverse ratios of the positive endpoints of these intervals.

**Which reading carries the response?** Let \(M_i\) and \(h_i\) be the measured mean and half-separation. Averaging the four cross powers gives

\[
 A_{ij}=\|M_i-M_j\|^2+h_i^2+h_j^2.
\]

All mixed products of this uncorrected table have magnitude below .00006, consistent with zero. The paired ruler subtracts \(\sqrt{A_{ii}A_{jj}}\). This adds precisely \((r^\top h)(q^\top h)\) to a mixed product. More generally

\[
 D_{\lambda,ij}=A_{ij}-(1-\lambda)(A_{ii}+A_{jj})/2-\lambda\sqrt{A_{ii}A_{jj}}
 =\|M_i-M_j\|^2+\lambda(h_i-h_j)^2 .
\]

Every \(\lambda\ge0\) preserves the underlying counts. The planar choice gives no depth. Every positive choice produces the same ideal ratio of the two active responses. Reading the width as an internal property with a mutual interaction is observationally equivalent here. The comparison cannot fix \(\lambda\).

## Separate native test using first support

Use the same five primary holders and free return as [the four-site test](pair_transit.py). The prescribed repetitions are BC, AB together with CD, then DE. Use the strict odd BC birth. On the other nine settings supply W in path order 4,5 at the starting pair and 2,3,1 in order elsewhere. Only the terminal W placement is resolved on each fresh copy. The 160-bit registered gates and exact swap support give structural zeros before onset and rates above .00823 at onset for all 90 ordered changes. The independent dense check replays every onset. With 4096 independent copies per setting the probability of any miss would be below \(90(1-.00823)^{4096}<2\,10^{-13}\). This is a prospective sampling bound.

Let \(R_{ij}\) be any common symmetric conversion from the two first-support counts to a squared range. Contracting the ten-site table with the same rows and columns gives

\[
 \begin{pmatrix}
 0&(R_{22}-R_{12})/2\\
 (R_{12}-R_{11})/4&(R_{22}-R_{12})/4
 \end{pmatrix}.
\]

The determinant is strictly negative for \(R_{11}<R_{12}<R_{22}\). No identification of a scheduled layer with elapsed time enters. This excludes this first-support instrument as a squared range for a single spatial depth over the measured affine centres. It leaves open a different signal or a different interpretation of the centre readings.

## Radio comparison

Derived from [Tang, Zhang, Wang, Lian and Zhang (2025), Figshare v1](https://doi.org/10.6084/m9.figshare.28121846.v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [reader](range_comparison.py) verifies archive SHA-256 c681273c7a7fdda12aaee8c3c8c62c30a4f48f58071fe8eb06e5323c49e151d0 and checks the exports against all 480 raw range frames. The files labelled as distances between mobile labels are calculated from positions in the archive's Distance_L_L_comput.m. They cannot supply an independent range here.

Use the supplied vertical pairing of four horizontal positions. In each of the three two-against-two splits, give one panel channels 2 and 4 and the other 3 and 5. Interchange channels and test both prediction directions. For each panel the statistic is the change of the lower-minus-upper squared reports averaged across its two baselines and two channels. A constant factor cancels. Take every pair of visits to the **same** label. Seven labels give 735 changes over the fifteen odd visits and 735 independently reserved changes over the fifteen even visits. Static station-by-label offsets in squared range cancel. The changes share records, so their number is no independent sample count. No length scale or target positions enter this fit.

| Arrangement | Positive training slopes | Largest held relative squared error | Upper bound under half-unit perturbations | Unit gain beats zero |
|---|---:|---:|---:|---:|
| Climb | 12/12 | .946 | .959 | 0/12 |
| Straight | 0/12 | 1.002 | 1.008 | 0/12 |
| Circle | 12/12 | .877 | .916 | 6/12 |
| Disperse | 12/12 | .958 | .979 | 4/12 |

The straight error figures retain unconstrained negative slopes. They fail the sign test. In all other arrangements changing the calibrated gain's sign makes every score worse than zero.

**Comparison with no fitted gain.** On just the held changes the normalized product \(x^\top y/(\|x\|\|y\|)\) has lower bounds .2150, .3175 and .1981 for every respective climb, circle and disperse assignment including half-unit perturbations. The straight assignment has no common positive bound. On the three held v4 changes the corresponding lower bound exceeds .6118 in all four directions including the trit allowances. A shared positive response under this test does not imply an equal response magnitude.

**Uncertainty.** For a half-centimetre perturbation, the square of a report \(r\) can change by at most \(r+.25\) in centimetre units. The reader propagates integer bounds for all sums, squares and cross products. It uses exact rational ratios for the gain interval. For fixed test inputs the relative error is convex in \(g\), so the larger adverse endpoint bound covers the entire interval. Perturbations include calibration and testing. This is a sensitivity test at fixed station pairing, with no claim of an empirical half-centimetre sensor tolerance.

**Separate scale check.** Only after the held scores, use the supplied common station height difference and scheduled reference changes. At the nominal scale these reference changes predict the observed contrasts better than zero in 12, 6, 12 and 8 cases respectively. In the reverse direction the counts are 12, 0, 8 and 2. The denominators differ. No universal unit-gain agreement or free-space propagation mechanism follows.

## Replay

From the research repository root with the Figshare zip as the archive argument

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.depth_check" "$archive" | cmp - "$k/depth_check.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_depth_check.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/DepthCheck.lean")
~~~
