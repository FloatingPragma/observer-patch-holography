# A direction attached to each return checks the clock

**Two translated launches let observer 2996 recover the effective clock spacing, delay and bearing without the controller's stop labels.** The same data and a calibrated transfer gain recover the source moment E. Pooling the appointments hides a clock error. Even keeping the appointments can hide a shorter delay and a tilted direction.

[Calculated records](two_dates.json) · [Decoder](two_dates.py) · [Independent angular sums and interval bounds](test_two_dates.py) · [Checked calibration identities](TwoDates.lean) · [Material detector](four_taps.md)

## 2a · Keep the same trials

Use the [two-copy pulse](mark_limit.md) and four-sign handoff on holders 2967, 2964, 2996, 2984, 3028. These are simulated follow-ups on Level 4 of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the four matched writes and the [separate input calibrations](four_taps.py). The probability that the lower is home at write four has baseline \(B=.118062364255648\) and gain \(k=.007812443149487\) per unit of input parity mean.

Supply a direction ν with density \(2|u\cdot\nu|\) relative to uniform, a known unit mask axis u, and appointments −,+ labelled 15/32,17/32 with probabilities 17/32,15/32. The parity includes \(\operatorname{sgn}(u\cdot\nu)\) and phase \(f=+1,-1\) respectively. For each slot retain the home bit Y and ν on **every** trial. Compare the centred width 1/80 launch and the same profile translated by six E,D sweeps. The controller uses the nearest sweep to
\[
 360+A+R\,e\cdot\nu.
\]
A is the slot offset from the initial pulse centroid, R the positive delay in sweeps, and e an unknown unit direction. Do not give A, R, e, N or the selected sweep to the decoder. Assume repeatable parameters across the two translations, and complete coverage of every occupied bin.

For either slot write \(D=f(\mathbb E Y-B)\) and \(C=f\mathbb E[\nu Y]\). Let \(q_j\) be the two-copy sign correlation before the mask on bin j relative to 360. Its sum Q is unknown. The centroid x is 0 or 6. Write \(\sigma^2\) for its variance including 1/12 from bin width. Translation keeps both Q and variance fixed. With \(\lambda=u\cdot e\), set
\[
 I_0=Q/R,\quad I_1=Q(x-A)/R^2,\quad
 I_2=Q[(x-A)^2+\sigma^2]/R^3 .
\]
These are exactly the integrals of the stepwise correlation times \(1,z,z^2\) in \(dz\), \(z=\nu\cdot e\). At fixed z, ν has azimuthal mean ze under the uniform law and transverse second moment \((1-z^2)(I-ee^T)/2\). The mask sign and sampling density combine to give \(2u\cdot\nu\), cancelling the 1/2 in the uniform z measure. Therefore
\[
 D=k\lambda I_1,\qquad
 C=k\left[\lambda e I_2+(u-\lambda e)(I_0-I_2)/2\right].
\]
The baseline contribution to C vanishes by antipodal symmetry.

## Invert each slot separately

Take Δ as translated minus centred. Neither the absolute gain nor the variance enters this inversion. Require positive Q and gain, nonzero projection and \(A\ne3\).
\[
 A=-6D(0)/\Delta D,\quad
 V=\frac{\Delta C}{(6-2A)\Delta D}=\frac{3e-u/\lambda}{2R}.
\]
With e supplied, \(R=(6-2A)\Delta D/(e\cdot\Delta C)\) directly. [Lean](TwoDates.lean) checks the offset, this projected delay, the component identity for V and the affine clock cancellation below, conditional on the angular moment laws.

For \(w=\operatorname{sgn}(\Delta D)u\cdot V/|V|\) and \(h=\sqrt{1+3\lambda^2}\), one has \(w=h-2/h\). Hence
\[
 h=(w+\sqrt{w^2+8})/2,\quad
 \lambda=\operatorname{sgn}(\Delta D)\sqrt{(h^2-1)/3},\quad
 R=\frac{h}{2|\lambda|\,|V|},\quad e=\frac{2RV+u/\lambda}{3}.
\]
At \(\lambda=0\) every perpendicular bearing gives the same D and C. At \(A=3\) use another translation. The recovery assumes the stated linear delay rule. Arbitrary angular gains or distorted sampling need separate checks.

Test for the same R and e in both slots. Under an affine clock map \(A_\pm=T m_\pm-W\), the two settings determine
\[
 T=16(A_+-A_-),\qquad W=(15A_+-17A_-)/2.
\]
For the effective chart these are sweeps per unit and sweep age of the first pulse centre from the extrapolated zero. Two values determine an affine map and cannot establish linearity. With independently counted blank c and gain k, each slot now gives
\[
 Q=R^2\Delta D/(6k\lambda),\qquad E=2WQ/c^2.
\]
Indeed the [signed comparison](signed_marks.py) gives \(q_j=\pi c^2 h_j^2/(2T^2)\) for the pulse derivative in these units. The launches stay at \(N=960\). For the same discrete primitive g, the derivative in the inferred chart is \(h_j=T(g_{j+1}-g_{j-1})/2\), so \(h_j/T\) is unchanged. The centred moment is \((2/c^2)\sum_j(W+j)q_j\). The calculation recovers \(Q=.01097682739\) and \(E=13.81219330\), agreeing with the separate sign scan and [E-only estimate](single_stop.md). Conversely the independent E reading predicts k with no use of its magnitude in the angular inversion.

## Two controls that fool the unweighted readout

* The pooled rate minus B is \(k\lambda Q(W+x)/(16R^2)\). Change offsets from (−30,30) to (−15,47). This resamples the appointments at T=992 instead of 960 sweeps per label unit with the same source. It leaves W=480 and every fully covered pooled reading unchanged. The **difference of slot rates** on the centred far launch changes from zero to \(-1.90569\,10^{-7}\). Reserve shifts −30 and +30 at R=120. On the nominal clock each matched slot returns to B while the opposite slot exceeds B by more than \(3.5\,10^{-7}\).
* Keep the aligned near setting at R=60. Replace the aligned far setting at R=120 by \(R'=60\sqrt2\) and \(\lambda'=1/2\). The ratio \(\lambda/R^2\) survives, so both slot rates at **every** fully covered shift agree. The factor of four between the uncorrected responses now spans a delay ratio of √2, an apparent fourth power. One direction component \(u\cdot C\) at the first centred far appointment changes from \(4.65218\,10^{-8}\) to \(3.62543\,10^{-7}\). Keeping the directions distinguishes this change. Correcting for the recovered projection gives the inverse square in **controller delay**.

Across all six panels including reversed and oblique bearings, absolute error \(10^{-12}\) per raw component, B, k and c allows errors below .6 sweep in R, .24 in T, .12 in W and .2 in E by interval arithmetic. These are sufficient precision requirements with exact translation and mask assumptions. Both specific control discrepancies already separate at \(10^{-8}\) absolute error per mean.

**2b · What would still change the distance law?** A common map from measured delay to physical range has yet to be tested on these signals. Assigning range proportional to R or to \(\sqrt R\) preserves every report here and changes the power of the range. The [current construction](../row_28/current_field.md) uses the same linear delays as inputs. Its [clock comparison](../row_28/guide_spectrum.md) tests detector assignments. A proper clock, independent physical range and acceleration calibration require additional evidence. The four writes describe a prepared contact response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.two_dates"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_two_dates"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TwoDates.lean)
~~~
