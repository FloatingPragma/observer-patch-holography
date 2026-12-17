# Motion from one terminal electric bin

**2a · What can P and Q recover?** At a chosen delay ask only whether the third field write gives bin zero. This identifies G. A list of 111 such frequencies determines every change of every site probability for any common launch on this eleven-site sector. Nine additional frequencies, using the same question after one local sign reversal at launch, determine every calibrated effect on the sector.

**2b · Motion and shared dates.** On the blinded launch both receivers predict mean motion in three directions from the 111 free readings alone. All ten mean speeds exclude zero on their [matched G-reference clocks](rail_clock.md). Without a reference for the initial position the free readings do not in general fix any absolute coordinate of the mean. The nine controlled readings resolve that ambiguity. A particular intervening path on an unmarked copy remains unspecified.

[Blinded counts](rail_blind.json) · [Inference](rail_tomography.py) · [Receipt and intervals](rail_tomography.json) · [Independent tests](test_rail_tomography.py) · [Lean inequalities](RailTomography.lean) · [Changing the clock reference](rail_reference.md)

## Apparatus and measurement

Use release `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The contacts are enrolled. The repeated trials are simulated follow-ups. Use the [eleven-site chart](rail_motion.md) GABCDEHJKLF, G at 1597177767, one positive charge, fixed exterior at G, registered visits and matching electric fluxes. P reads seam 1597177765–1597177786 and Q seam 1597177412–1597177456. Each team uses its own calibrated chart and clock.

Supply independent copies of the same unknown preparation, including arbitrary coherences or mixtures over the eleven possible placements. Let complete returns pass without any site read. On a fresh copy one may apply \(I-2P_G\) once before the first return. The selected clock frequencies are extracted from the zero bin at the terminal stop only. The sign reversal is a supplied operation. The position and time calibrations come from separate experiments. No launch key enters the inversion.

## What the free returns determine

Write \(U\) for a complete return and \(z_i\) for its multipliers. In the return basis the effects \((U^n)^*P_G U^n\) have constant diagonal \(w_i=|\langle G|i\rangle|^2>0\). Every off-diagonal entry picks up its own ratio \((z_j/z_i)^n\). The constant and 110 ordered ratios are separated by chord distance above .000874. Vandermonde inversion spans every Hermitian off-diagonal direction and this one diagonal. The selected delays have the same rank by the interval certificate. A difference of two translates of any observable is off diagonal. Thus the change in the probability of each site and the displacement of the mean are fixed.

The remaining absolute questions have a precise boundary. Write \(Z_{xi}=|\langle x|i\rangle|^2\). Sites H and F meet E at the last two contacts. Each leaf is visited once. In a return eigenmode its population is unchanged by that contact. Conservation leaves the same population at E before each leaf visit. For a leaf amplitude \(h\) and incoming parent amplitude \(e\), the leaf equation is \((z_i-d)h=b e\). Both leaves have the same price, number of idle phases and contact. Equivalently define the amplitudes just before their respective visits. Then all idle factors can be put on the output side of this equation. The common stay modulus is less than one. Hence \(Z_{Hi}=Z_{Fi}\).

A ten-row minor has absolute determinant above \(7.58\,10^{-8}\). Therefore the only absolute site functionals determined by free G rates are combinations of normalization, G and the H minus F comparison. In particular sites A, B, C and J have affine volume determinant above .47 in either chart. No nonzero coordinate functional is constant on those four. A direct alternative in the receipt compares spectral mode 3 with a mixture of modes 4 and 5, indexed by increasing principal eigenphase. All free G rates equal .01897495 to displayed precision but the C probabilities differ by more than .353.

## Why nine sign-reversed questions suffice and are needed

Stack identity and the selected 111 free effects and nine controlled effects as rows in real Hermitian coordinates. The schedule is fixed by pivoting and determinant exchanges on the transfer law alone. The nine sign-reversed delays are 15, 124, 325, 335, 503, 510, 618, 882 and 896. At 224-bit interval precision the absolute determinant exceeds \(9.85\,10^{-72}\). Multiplying a target row by the inverse gives a score on one and the 120 observed rates. The minimum of 120 scalar probabilities for arbitrary effects follows from the affine dimension of normalized Hermitian comparisons. Opposite small perturbations of the uniform mixture witness every missing direction.

For the narrower task of locating the distribution, restrict to stationary diagonal perturbations invisible to normalization and G. These have dimension nine and give eight independent site directions. For the one invisible direction \(d\) of the site table, normalized by \(\|d\|_1=1\), a sign-reversed rate at delay \(k\) changes by
\[
 -4\Re\left(\overline{\sum_i w_i z_i^k}\sum_i w_i d_i z_i^k\right).
\]
The absolute response exceeds \(4.97\,10^{-6}\) throughout 2 to 1023. A sufficient family must contain at least one such question, since delays zero and one cannot supply eight independent answers. Thus it must distinguish an additional direction invisible to the site table. The [Lean rank lemma](RailTomography.lean) gives the lower bound of nine. This minimum concerns only the specified extra questions and delay range.

## Independent readings

Each frequency uses \(2^{30}\) trials. Reserve all direct position counts and the early sign-flipped and \(+i\) counts. The detector and signed law determine the scores before opening any held comparisons. Each team uses its own rates. The differences of site probabilities, H minus F and mean displacement ignore all nine controlled observations exactly.

* All 242 held position frequencies agree within .000853, with maximum allowance .00430. Changes agree within .000668. Displacements agree within .001149 per component. After the calibrated change of frame the two predictions for a displacement differ by at most .001365 in norm.
* In each frame the ten predicted mean displacement rows have least singular value above .08549 after uncertainty. The leading minors of their Gram matrix less .01 times identity are positive. The Frobenius norm of the error is below .01451. The two lists of componentwise velocity and speed intervals in the receipt use the separate clock bounds. Apply these dates only on matched triggers. The [source's own cycle average](rail_reference.md) gives a different scale.
* At stop three P predicts .220151 and Q .220135 for the reserved \(+i\) phase at G. The observed frequencies are .220123 and .220134. Substituting \(-i\) leaves a miss above .1045 even after allowances. The test establishes the phase sign relative to the registered exchange convention. Simultaneous conjugation of the apparatus and dynamics remains an alternative.

For a score with nonconstant coefficients \(a\) the allowance is \(9\,10^{-5}\|a\|_2+10^{-9}\|a\|_1+10^{-8}\). The last two terms allow per-rate numerical error and score rounding. Apply the corresponding range bound to each direct scalar comparison. The union bound for at most 4096 scalar tests is below .000229 conditional on the calibrated trials and apparatus. The independent tests use direct exchange exponentials, an arbitrary complex mixed input and the stationary alternatives. The Lean lemmas concern conservation and rank. Interval and numerical claims are certified separately.

## Replay from the research repository

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -m "$m.rail_tomography" | cmp - "$k/rail_tomography.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_rail_tomography.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RailTomography.lean")
~~~
