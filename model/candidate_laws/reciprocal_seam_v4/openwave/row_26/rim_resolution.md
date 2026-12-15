# What can a finite set of return times determine?

**Three distinct angles can test a de Sitter reference against flat optics. Even exact times and incidence angles at any fixed finite set of respondents on one rim leave its area change undetermined at fixed volume.** This distinction matters when applying the [short-return series](rim_series.md) to a changed source.

[Conditional calculation](rim_resolution.py) · [Numbers](rim_resolution.json) · [Direct ray checks](test_rim_resolution.py)

## 2a · A check on the blank alone

The [signed pilot calibration](test_seven_registration.py) on the twelve port settings gives, relative to any one of them, five inner products \(1/\sqrt5\), five \(-1/\sqrt5\) and one −1 besides itself. The check uses the v4 port service. **Supply** responders at the corresponding central angles θ on one physical sphere, calibrated prompt replies, and the sender's elapsed clock readings. Neither the availability of these responders nor this assignment of angles follows from the port service.

Write \(s=\sin(\theta/2)\), and use the three distinct nonzero s in ascending order. On a static optical space of constant curvature \(-\kappa^2\), \(f=\sinh(\kappa a)/\kappa\), \(R=Nf\) on the rim, \(p=f'^2\). Bisect the chord. The hyperbolic right triangle gives the proper half echo
\[
 \tau(s)=2R\frac{\operatorname{asinh}(\sqrt{p-1}\,s)}{\sqrt{p-1}},
 \qquad \tau_{\rm flat}(s)=2Rs .
\]
At a unit de Sitter blank \(p=1/(1-R^2)\). For readings \(T_i=B+C\tau_i\), \(C>0\), take \(Y=(T_2-T_1)/(T_3-T_1)\). This is the fraction of the integral of \((1+(p-1)s^2)^{-1/2}\) from the first to the third s accumulated by the second. Increasing p raises Y strictly since the ratio of the new weight to the old decreases strictly with s. Two readings admit arbitrary offset and scale. The third identifies p **within this class**.

| R | Y on de Sitter | First integer span over the half-tick error threshold |
|---:|---:|---:|
| 1/4 | .687679986 | 774 |
| 3/8 | .691062742 | 336 |
| 1/2 | .696115970 | 182 |

Flat gives \(Y_0=.685095954\). The linear residual \(T_2-(1-Y_0)T_1-Y_0T_3\) is \((Y-Y_0)(T_3-T_1)\). Errors of at most ε per reading cost at most \(2ε\), attained by moving the middle one way and the ends the other. For disjoint error boxes with errors on either model require residual greater than \(4ε\). The table sets ε to half a tick in the recorded reading and uses the **true** longest-minus-shortest span. This is a resolution target with exact angles. The [five-station returns](../row_27/port_clocks.md) have only two first-return lengths and no such calibrated angular assignment.

## Why repeating a finite choice does not supply the series

A fixed list of positive first times has zero cumulative probability below its minimum, even with arbitrary weights. Retaining a zero-time atom instead creates a jump. On the twelve settings without self, just below the first echo the uniform-sphere probability already approaches \((1-1/\sqrt5)/2=.276393\ldots\). Randomizing the choice or rotating the entire grid together does not close that gap. Fixed count bins have the same problem if only those bins are reported. A phase or interference measurement recovering sub-bin times needs its own calibration and would still face the angular issue.

For direct subtraction of the first two known terms at \(x=\tau/R\to0\), recovering the sixth coefficient robustly needs cumulative error \(o(x^6)\). Uncontrolled timestamp errors in units of R then need to be \(o(x^5)\), since the leading derivative with respect to x is \(x/2\). This concerns the local limit, not a fit to a specified profile.

## 2b · Exact ambiguity away from constant curvature

Start at a unit de Sitter blank in optical radius a, with \(f=\sinh a\), \(N=1/\cosh a\) and the rim at A. Keep **all** of N fixed. Change f smoothly in a thin rim collar. In addition to each central angle and echo, insist that each measured incidence α stays fixed. For each non-diameter chord set \(b=f(A)\sin\alpha\). Its turning point t solves \(f(t)=b\). Half its optical length and half its angular sweep are
\[
 \int_t^A\frac{(f,\ b/f)}{\sqrt{f^2-b^2}}\,da .
\]
These integrals are smooth near the blank by using \(\sqrt{f^2-b^2}\) as variable. The direct geodesics persist under sufficiently small smooth changes. An antipodal chord stays radial with length \(2A\).

Sort the distinct nonzero turns increasingly. Between each turn and the next (A for the last), put two nonnegative smooth bumps of disjoint ordered support, away from the collar. Each changes f without changing b. The first derivative kernels for length and angle are
\[
 K=-b^2/(f^2-b^2)^{3/2},\qquad K(2/b-b/f^2).
\]
The multiplier increases strictly, so the two weighted columns at that turn are independent. Later turns cannot reach these bumps. This triangular derivative is invertible. The implicit function theorem therefore preserves all the prescribed times and bearings **exactly** for any sufficiently small collar change. Spherical symmetry covers all rotations of these chords.

One further bump below the innermost positive turn preserves all those data. Choose its amplitude to keep \(4\pi\int_0^A N^3 f^2 da\) fixed, possible because its volume derivative is positive. Every radial proper distance remains fixed. The boundary area \(4\pi N(A)^2 f(A)^2\) can still change in either direction. Holding even \(f(A)\) fixed instead leaves both boundary derivatives of f adjustable. These are kinematic alternatives. They impose no stress signs or field equations.

At R=1/2 the replay changes \(f(A)\) by a fraction \(10^{-7}\). It solves the four matching equations and one volume constraint. The independent test launches rays at unchanged incidence and checks their final radius, direction and angle at the original time to \(5\times10^{-12}\), using the unrounded coefficients. This numerical check illustrates the local proof. It supplies no spacetime calibration for the v4 source.

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.rim_resolution
~~~
