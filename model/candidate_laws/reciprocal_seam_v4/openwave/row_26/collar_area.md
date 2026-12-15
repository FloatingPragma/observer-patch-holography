# Which local calibration would suffice in the empty collar?

**Only one scalar in each of two frames needs a local calibration.** If the first change of whole boundary area at fixed proper volume is read from regular local matter comparisons to the accuracy below, both exterior entropy slopes vanish. The [two clock means](middle_clock.md) alone admit either sign independently.

## 2a · What C and D already predict

Use either [compact pulse](pulse_curve.md) on its supplied two-sided thermal path. In the stated exterior window, take any event in the stationary band and either the rest frame or the radial frame \(U=(5e_0+3e_r)/4\). In the blank chart a sufficiently small diamond in that frame has closure in the open region where the original wave vanishes. The opposite coherent displacements therefore change no local scalar probabilities there. For the softened preparation they need agree only to first order.

* D fixes a local measurement on this scalar algebra. Its outcome law satisfies \(\|p_t-p_0\|_{\rm TV}=o(|t|)\) by [uniform agreement of bounded effects, step 4](thermal_curve.md#a-single-compatible-path). This also covers fixed finite experiments with local memories initialized independently. A small relative entropy of order \(|t|^{4/3}\) alone would not prove this rate.
* C uses the specified vacuum-subtracted matter entropy. By [restriction of the displacement cost](thermal_curve.md#one-preparation-for-all-three-observers), the softened shift on this diamond has cost at most \(\epsilon(t)^2\), since the original shift restricts to zero. Hence \(|\Delta S|/|t|\le\epsilon(t)^2+2K^2 |t|^{1/3}\to0\), with the common pulse cost \(K<118\). This proves a separate entropy statement without equating it to the entropy of D's outcomes.

## 2b · A sufficient physical instrument

For each frame let an independent survey compare the whole area and proper volume of local geodesic balls of radius \(\ell\). With δ the drive derivative at zero, the scalar to calibrate is
\[
 B_\ell=\delta A|_V=\delta A|_\ell-2\cot\ell\,\delta V|_\ell .
\]
Indeed the unit de Sitter reference has \(V'_0=A_0=4\pi\sin^2\ell\) in radius. Matching volume removes the radius shift. If estimated separately, area errors \(o(\ell^4)\) and volume errors \(o(\ell^5)\) suffice in the derivatives.

Suppose the survey has an independently verified readout
\[
 B_\ell=\left.\partial_t F_\ell(p_t)\right|_0+o(\ell^4)
\]
on the matched preparations. Each fixed map is locally Lipschitz in total variation at the blank. For instance a bounded local score works. Its gain can depend on radius. A finite calibration can compare area and probability slopes on independent controls spanning the admitted tangents, then hold out the pulse. For a linear readout the exact test on that span is that every null direction of the probability derivative also annihilates the survey derivative. The same control must cover clock, apparatus and surface motion, including any source-dependent change of the readout.

Take the drive derivative **before** shrinking the balls. D's estimate kills the readout term. Require C's matter slope to transfer to these adjusted balls with error \(o(\ell^4)\) under the same subtraction. Dividing by \(4\pi\ell^4/15\) gives \(b_0=b_U=0\). Upper bounds on both remainders suffice for the right-sided signs. Under the [spherical small-ball hypotheses](three_rims.md) equality implies \(m'=0,\ D=m\), so one clock mean fixes \(D=P/(10+C(3/8))\). Its agreement with \(E/(4\eta)\) is a separate strength test.

This calibration of \(B_\ell\) is open on v4. It would allow changes of individual distances and tides. The pulse argument controls the local matter algebra only. It supplies neither an identification of its readings with proper area nor the [physical entropy ceiling](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L53).

## Control that passes both clock means

Add a first-order conformal factor \(\exp(2t\psi(r))\) to the metric, with smooth support strictly inside \((1/4,3/8)\). These are alternative geometries prior to imposing the local bounds. The three named rims and endpoint clocks agree. The unparameterized null rays agree under the conformal correspondence. Their intersections with fixed interior areal stations can change. Restoring areal radius gives the [residuals](turn_band.md)
\[
 \Delta n=\psi/q^2,\quad
 \Delta m=-r^2q^2\psi'-r^3\psi,\quad
 \Delta D=r^2(1-2r^2)\psi'+2r^3\psi,\qquad q^2=1-r^2 .
\]
The spatial integrand changes by \(-(\psi/q)'\). The radial echo integrand changes by \(-(r\psi/q^2)'\). In [Middle's comparison](middle_clock.md), the remaining spacing numerator changes by \(\int W\psi\,dr\) with \(W=(p+1/q^2)/q^2,\ p=1/[q^2(1+10rq^2)]\). Set \(\psi=f'/W\) for smooth compactly supported f. Both P readings are unchanged. The individual interior clock ratios can differ.

At \(r_*=5/16\) choose \((\psi,\psi',\psi'')=(A,0,B)\) by taking the cubic Taylor primitive of \(W(A+B(r-r_*)^2/2)\) with a smooth cutoff. Then
\[
 \Delta b_0/\eta=6A+2q_*^2 B,\qquad
 \Delta b_U/\eta=(25/16)\Delta b_0/\eta-27A/8 .
\]
These span both signs. The [test](test_collar_area.py) differentiates the radius change directly, obtains \((1,0),(0,1)\) exactly and integrates all three residuals separately. Negating f reverses each response.

Even finitely many additional smooth weighted means of the metric and its derivatives cannot fix these pointwise signs. After integration by parts their variations are moments of \(\psi\). Bumps avoiding \(r_*\) have dense image in the full moment image by cutting out shrinking neighbourhoods. That linear image is finite-dimensional and closed. Subtract an auxiliary perturbation away from \(r_*\) with the same moments to retain the prescribed local derivatives. This argument concerns first variations and leaves open a full calibrated interior profile.
