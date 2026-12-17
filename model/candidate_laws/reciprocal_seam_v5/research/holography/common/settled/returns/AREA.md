# What would fix the area of these three balls?

**2b · An exact ambiguity.** Even granting the [source line](README.md) every proper radial distance from every point on it, all the stationary clock readings, and the exact proper volumes of the three radius-three balls, their three area responses are **independently free**. This holds for metric completions constrained by these comparisons alone. It does not assert that every such completion obeys a future OPH rule for transverse measurements.

[Inputs and calculation](area.py) · [Rational coefficients](area.json) · [Integral checks](test_area.py) · [Earlier one-centre examples in the spacetime paper](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3927)

## One common geometry for all three centres

Put the source contacts on an axis in contact units. Write $z_i=5,6,7$, $R=3$, and let $\rho,\phi$ be cylindrical radius and angle. Use the static test metric
$$
 -dt^2+dz^2+d\rho^2+\rho^2(1+\textstyle\sum_i\epsilon_i f_i)^2d\phi^2.
$$
Here $t$ labels a possible synchronized chart. Elapsed times are read locally. From any point on the axis to any point off it, ignoring the nonnegative angular cost bounds the distance below by the Euclidean meridian distance. Constant $\phi$ attains this bound. The measured line, radial null delays, stationary proper clock rates, ball membership and every radial range from an axial centre are unchanged. Static test clocks impose no cosmic time on the records.

Within $|u|=|z-z_i|<h=1/16$ let $\rho_*=\sqrt{9-u^2}$, $w=\rho-\rho_*$, $v=\phi-\phi_i$ in a small angular patch. Set $B(t)=(1-t^2)_+^6$. Extend by zero outside the patch. Take
$$
 F_i=\rho_*w B(w/h)B(u/h)B(v/h),\qquad
 f_i=\rho^{-1}\partial_\rho F_i.
$$
The functions $f_i$ are $C^4$. Smooth compact bumps with value one at zero also work. Supports are disjoint and $\rho>2.9$. Even the nearest other centre is at distance greater than $\sqrt{2.9^2+(1-h)^2}>3$ on this support. The metric is regular for $|\epsilon_i|<1/14$ by $|f_i|\le 3(1+12)/2.9<14$. Each patch stays outside every radius-two ball.

* The exact spatial volume element changes by $\epsilon_i \partial_\rho F_i\,d\rho\,dz\,d\phi$ on patch $i$. Its integral inside this ball is zero since $F_i$ vanishes on the axis and at $\rho_*$. Thus the volumes at radii two **and** three stay fixed.
* On the rim $f_i=B(u/h)B(v/h)$. The area element becomes $R(1+\epsilon_i f_i)\,dz\,d\phi$. Hence
$$
 A_i=36\pi+\epsilon_i\,3h^2\left(\int_{-1}^1 B(t)\,dt\right)^2
     =36\pi+\epsilon_i\,\frac{16384}{3006003}.
$$
No linearization was needed. Put $\epsilon_i=\alpha_i(x-1/2)$ near the fair source. The same radial data then admit any triple of first derivatives, including zero, either sign, or the predicted one. The sign test distinguishes an area law from a choice of how to draw the transverse geometry.

If finitely many other unique straight shortest paths are specified in a flat fit, choose a rim point off their compact union and shrink the patches there. A detour through a compact patch disjoint from one such segment costs a strictly positive excess in its Euclidean length by the triangle inequality and compactness. Sufficiently small perturbations cannot remove that excess. This extension requires the stated fit and uniqueness. It does not preserve a supplied continuum of tangential distances. Nor does a bump away from the centre change that centre's limiting small-ball curvature.

## Two independent ways to decide the question

Take derivatives per unit increase in $x$, transferring probability from AC to BD. Define $b$ as the independently calibrated proper area of one additional unresolved binary channel. The [return theorem](README.md#the-finite-radius-constraint) predicts
$$
 \frac{1}{b}\,\partial_x(A|_V)_{5,6,7}=(2/3,0,-2/3).
$$
At equal proper volume, two outer shifts have opposite signs and the middle one vanishes. These relations require no fit for $b$. Their magnitude at the Einstein coupling requires $b=4G\ln 2$ in natural units.

1. **Transverse distance.** In the round family, a measured great-circle length $C$ gives $A=C^2/\pi$. The predicted changes of $C^2$ are $\pi b$ times the triple above. One short tangential baseline inside a known nonzero patch also distinguishes the constructed examples. For unrestricted angular structure, use an integrated angular area element obtained from two independent transverse displacements and their included angle over the rim, with a coverage and resolution bound. One great circle can miss a patch.
2. **Two volumes.** Let $D(s)=-\partial_x V(s)/A_0(s)$ at fixed proper radius $s$, the change in radius required to restore volume. The [coarea calculation](../../nesting/volume/README.md#deriving-the-test-from-two-volumes) gives $D'=-\partial_x(A|_V)/A_0$. Assume the flat reference, physical contact spacing $d$ and the same identification for all intervening radii. Write $t=s/d$, $L=(z_i-5)^2$, $U=(z_i-7)^2$. On $2\le t\le3$ the return weight difference is $(L-U)/(2t)$. Then
$$
 \frac{4\pi d}{b}[D(3d)-D(2d)]
 =\int_2^3 \frac{L-U}{2t^3}dt
 =(-5/36,0,5/36)_i .
$$
The intermediate smooth profile is an extra hypothesis beyond the sampled contact cuts. A bound $e(s)$ on the absolute fixed-volume area residual adds at most $\int e(s)/A_0(s)\,ds$ to the unscaled radius difference, plus the two endpoint measurement errors. The compensated examples above have zero radius difference. This test can reject them even when the endpoint areas have been set by hand. Passing one integrated comparison does not prove every intermediate relation.

**Status.** [The matched Level 202 source](../residence/README.md) and [both rulers](prefix.json) supply the transfer and comparison locations. No archived transverse area or calibrated shell-volume variation for this same transfer is used here. The predicted numbers are targets. The earlier [angular bound](../angular/README.md) concerns a different named contact. The new result supplies no warrant for a change in the Collider's World scale.
