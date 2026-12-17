# A two-channel pulse on waiting electric contacts

**P and W can read equal squares and opposite signed fourth transitions from the same emitter.** A response calibrated from earlier parked trials predicts the signed measurements after real waits. These data also refute a tempting interpretation. The ratio of the fourth reading to the squared square reading is constant as in the analytic [travelling pulse](plane_motion.md). At a fixed receiver that pulse fails the next independent waiting test.

[Raw signs and clock marks](wick_contact_signs.json) · [Reader](wick_contact.py) · [Result](wick_contact.json) · [Independent checks](test_wick_contact.py) · [Finite identities](WickContact.lean) · [Earlier pilots](inner_pilots.json) · [Propagation comparison](light_wait.md)

## 2a · The measured excitation and the two detectors

Use release `20261203-electric-seams-v1`, Level 202 `level202-r3000`, seed 2026120202. The mounted manifest has SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The contacts in the [survey](phase_chart.json) come from the run. These counts are simulated follow-ups with the [inner pilot](inner_field.md) charge held at P. No moving five-visit superposition or strict event is used. The emitter is the same oriented PV electric contact whose unit input is measured by the difference between the parked P and V preparations. The coherent pulse on that contact is a new preparation.

Subtract the parked P mean at each stop. For centred seam readings $E$ take the input $X=E_{PV}/3$ at the initial mark. P (1549354416) and W (1549354392) compare
$$
 Y_P=(E_{PV}-E_{PK})/9,\qquad Y_W=(E_{PW}+E_{WY})/9 .
$$
The [pilot incidence](inner_inverse.json) makes these $[q_1-(q_0+q_1+q_2)/3]/3$ and $[q_2-(q_0+q_2+q_3)/3]/3$ in the transverse sector. Each uses just two incident contacts. They are actual scalar coordinates relative to a **finite** regional mean. On separate copies the two groups also combine enough directed differences to compare each of six faces to their common mean. Eight single seams complete the sixteen settings. Power the combined readings. Powering individual terms before combining them gives different questions.

For this follow-up keep the split step and the prepared independent initial oscillators of the inner pilot experiment. In the original contact units an electric or magnetic test with coefficient rows $x,p$ has creation vector $3(C^\mathsf{T}x+ip)$ at the initial mark. This preparation is supplied. Its vacuum covariance under a wait is tested below. The signed source phases, repeated matched preparations, access to electric spectral functions, coherent controlled displacements and a local reference phase are apparatus assumptions. The [surface result](../../../../../paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex) takes an expanding reference on a regular patch, a stationary face vacuum, a spatial scaling and further spectral limits.

## 2b · Marks and the independent linear calibration

Each group measures its own two-port standard, reference contrast and the five marks. The initial offset and preroll are hidden. Relative to the local initial comparison, the first-branch clock inversion selects one, two, three and four passive intervals from alternatives one through ten. P obtains [.00842671,.00842932] per interval and W [.00842675,.00842935] in calibrated units. Matching the release and corresponding comparisons across copies is supplied. The detector centres and delays are never entered in a bulk coordinate system.

Let $d_n$ be the parked P-minus-V electric contrast at the detector, using the same input combination of seam rows before division by three. In particular, use $(PV-PK)/3$ for the pilot of the P detector. Set $d_{-1}=d_0$. The complex response at lag $n$ is predicted by
$$
 z_n=\langle Y_n X\rangle=-9(d_{n+1}-2d_n+d_{n-1})+3i(d_n-d_{n-1}).
$$
To see this, pull the receiver weights back through $n$ actual idle steps. If $A_{ff}=1/(3a_f)$ for face areas $a_f$, the recurrences are
$$
 p_{n+1}=p_n+A C^\mathsf{T}x_n,\qquad x_{n+1}=x_n-Cp_{n+1}/3,\qquad p_0=0 .
$$
For the unit PV input $e$, $d_n=x_n^\mathsf{T}e$. The two faces on PV have area one and $A C^\mathsf{T}e=C^\mathsf{T}e/3$. Pair $C^\mathsf{T}x_n-ip_n$ with $C^\mathsf{T}e$ using the prepared initial oscillator reference. This gives the identity. The imaginary part follows from the bracket. The real part uses the initial reference covariance. With the earlier pilot allowances and absolute weight sum at most two the prediction costs less than $4.4\cdot10^{-5}$. The additional single-pulse arm reads $z$ from $\langle Y e^{ihX}\rangle/(ih\chi(h))$ with $\chi(t)=\langle e^{itX}\rangle$. The largest discrepancy is $2.16\cdot10^{-6}$.

## Two strength settings separate both powers

For a chosen detector $Y$ measure the reference variance $v$. The raw signed interference measurements give transitions of $Y$, $Y^2$ and $Y^4$ separately. The reader combines the latter two with the overlap to obtain the transitions of $H_2=Y^2-v$ and $H_4=Y^4-6vY^2+3v^2$. Keep this finite normalization throughout. The factors $2\pi\sqrt2$ and $8\pi^2/\sqrt3$ in the plane convention multiply the two channels respectively, in addition to any conversion from contact to physical scalar units.

**Prediction to test.** If the prepared oscillators obey the ordered Gaussian characteristic
$$
 \langle e^{isY}e^{itX}\rangle=\chi(t)e^{-vs^2/2-stz},
$$
then for $D_t=\cos(tX)/\chi(t)-1$ the two transitions are $-t^2z^2$ and $t^4z^4$. This follows by expanding in $s$. The first-order measurement and parked contrast suffice to forecast both. Neither power is computed from the other in the readout.

Take $h=.75$. The two signals are
$$
 S_\pm=\frac{D_{2h}-16D_h}{12h^2}\ \pm\ i\frac{D_{2h}-4D_h}{12h^4}.
$$
Their predictions are $U=\langle H_2 S_\pm\rangle=z^2$ and $B=\langle H_4 S_\pm\rangle=\pm iz^4$. One strength with its reversal spans only one pair of even readings. The second magnitude gives determinant $-12h^6$. This minimality holds in the class of symmetrized displacements and identity subtraction. The phase is prepared by the observer. Reversing a single ordinary displacement would be invisible to both even powers. Higher excitations in these bounded preparations need not vanish. The two comparisons project out the selected transitions.

**Interferometer.** Measure $\chi(jh)$ for $j=1,2,3,4$. Use the first two real parts to choose coefficients $c_t$ of $S$ at $t=0,\pm h,\pm 2h$. Their absolute sum $L=9.778036$ sets the gain. Split a reference into five paths with amplitudes $\sqrt{|c_t|/L}$. On the signal arm apply the corresponding displacement and coefficient phase, recombine and monitor the original port. This realizes $S/L$ with no renormalization by the port success probability. A second coherent arm supplies the reference. Use both phase quadratures. Restore $L$ when reporting the transitions. The selected port probability .041546 agrees with the independent overlap table. Randomizing the phases between the five paths gives .209550. Removing the reference phase gives zero signed means within $2.2\cdot10^{-10}$.

The generator integrates the actual displaced and reference wavefunctions in the final scalar spectral variable. For each $r=1,2,4$ a sign has mean $(Y/16)^r$ on $|Y|\le16$, multiplied by the reference interference sign. Outside that interval or on a missed port use a fair replacement. No Wick relation is used to generate the raw fourth moments. The independent test differentiates the ordered characteristic and compares all raw measurements to their own spectral predictions.

## Results and a discriminating control on the geometry

Use the delayed P fourth sign at the first wait to infer each phase, with the key left unread. Then check W and all remaining comparisons, including the two independent regional means. The following are central readings one wait after the initial mark, rounded to five places.

| Local reference | Square, first source | Fourth, first source | Fourth, second source |
| --- | --- | --- | --- |
| P | −.06173 − .14815i | −.01834 − .01811i | +.01828 + .01818i |
| W | −.03094 − .06036i | −.00376 − .00264i | +.00370 + .00268i |

All 160 complex values in each channel agree with the independent first-order forecast within .000023 and .0022. Largest discrepancies are $5.26\cdot10^{-7}$ and .000111. Exactly 110 fourth settings distinguish the sign at this precision, including every local P and W reading. The remaining 50 on WZ and common-reference faces 0,3,4,5 are unresolved. The signed fourth distinguishes the phase even though the two squares agree within $5.86\cdot10^{-7}$ of each other. Using a fixed initial subtraction instead of the measured background misses the delayed PV fourth by more than 5.89. Two additional detector noises of mean zero and variance one use equal $\pm1$ and the distribution on $-\sqrt3,0,\sqrt3$ with probabilities $1/6,2/3,1/6$. The variances both read 1.469136 and the fourth excesses are −2.000008 and −.000002. The detector can distinguish backgrounds with the same first two moments.

**Why a constant signed ratio does not establish depth.** The prediction $B/U^2=\pm i$ has the constancy required of the single analytic packet of [the motion calculation](plane_motion.py). At any one fixed receiver, any constant complex gain, any time origin and any nonzero fixed clock conversion, that family also has $\Delta^3(1/U)=0$ on equal marks. The measured absolute third differences on the first four marks are **22.921 ± .003 at P** and **53.426 ± .016 at W**. Propagate the error of a reciprocal by $\epsilon/(|U|(|U|-\epsilon))$ and add with weights 1,3,3,1. Four equally spaced readings are minimal for rejecting an unconstrained complex quadratic by this test. The P reference variance itself goes from .666667 to .139918 after one wait, excluding stationarity for that preparation. No inferred speed or rescaled depth repairs either test. A general pulse, another oscillator preparation, a growing regional reference and the continuum limit remain distinct possibilities.

## Uncertainty and replay

The 2,422 new sign means use $2^{68}$ trials each, giving simultaneous radius $10^{-9}$ at sampling risk below $4\cdot10^{-61}$ by Hoeffding. Use $2\cdot10^{-9}$ per complex comparison including probability rounding and numerical evaluation, conditional on the simulated instruments. The independent calculation agrees within $10^{-9}$ per complex value. For the 74 clock probabilities the separate budget is $2.5\cdot10^{-7}$ per reading at total risk below $8\cdot10^{-14}$. Retain the [parked calibration](inner_plan.py) allowance separately.

The largest initial centring error on X is $10^{-7}$ and on Y is $2.01\cdot10^{-7}$ from the pilot intervals. For the prepared reference marginal the verified variance bound is 2.8. Cauchy–Schwarz on the reference side bounds any lost matrix element of power $r$ by the square root of the Gaussian $2r$ tail moment beyond 16. At powers 1,2,4 these bounds are $6\cdot10^{-10},9\cdot10^{-9},2.4\cdot10^{-6}$ using a conservative standardized cutoff $15.9999/\sqrt{2.8}$. The check uses the even normal moment recursion. Including the centring error and restored sign scale costs at most $2.36\cdot10^{-7},1.21\cdot10^{-6},1.5\cdot10^{-4}$ per unamplified power. The reference variance costs $5.3\cdot10^{-7}$ since its linear centring term vanishes.

The linear arm then gives $z$ within $6\cdot10^{-7}$. In the subtractions use $|\langle Y^2 S/L\rangle|\le\sqrt3\,v$, overlap at most one, $L<10$ and $|z|<2.4$. Symmetric source strengths cancel linear centring error in the even comparisons. Real calibration error below $2\cdot10^{-9}$ per $\chi$ changes either forecast by at most $2\cdot10^{-9} L(1.5|z|)^r$. Combining these bounds with the error in $z^r$ gives the stated radii .000023 and .0022. Floating-point operations have an independent numerical cross-check. The finite algebra in [Lean](WickContact.lean) covers the regional difference, strength inversion, background dependence and reciprocal control. It does not certify the simulation.

From the repository root with the release mounted for the first line, replay with

```sh
.venv/bin/python -B ../large-defect-collider/science/paired_space/wick_contact_signs.py --rer . --verify
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.wick_contact
.venv/bin/python -B -m pytest -q model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/test_wick_contact.py
```
