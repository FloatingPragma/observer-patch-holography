# One oblique return tests both bearing and delay

**2b · Conditional prediction.** Use the [two shell clock profiles](../row_26/shell_cone.md) before sending any oblique test ray. For the stationary exterior satisfying both profile equalities, the bend change is **.39763057 T** radians and the excess round-trip delay change on Middle's clock is **.03749087 T**, per unit drive. Use the independently calibrated [source strength](../row_26/shell_readout.md) \(T=E/(4\eta)\). The profiles alone also predict the two readings when those equalities fail.

[Calculation](cone_ray.py) · [Synthetic examples](cone_ray.json) · [Independent ray shooting](test_cone_ray.py)

## Hold out the whole flight

Middle at fixed areal radius \(w=3/8\) launches at angle \(\alpha\) to the outward radial direction, \(\sin\alpha=1/3\). An array on Outer at fixed \(v=1/2\) records the landing azimuth Φ from the launch meridian and local propagation angle β to the outward radial direction, then returns the ray along its path. Compare the same launch setting on fresh trials. The receiving home may change, unlike the [fixed receiver comparison](rim_bearings.md). Keep misses. Report bend \(\Phi+\beta-\alpha\) relative to its blank value, which is already nonzero. Middle compares the return interval to the earlier radial one after correcting both turnaround delays. No common clock origin is needed.

Let \(q=\sqrt{1-w^2}=N(w)\). Middle's radial half echo divided by q gives range x, reaching X at Outer. In \(ds^2=N^2(-dt^2+dx^2)+R^2d\Omega^2\), conservation of angular momentum divided by frequency gives \(B=w\sin\alpha/q\). The local squared sine is \(u=(BN/R)^2\), the outward cosine \(c=\sqrt{1-u}\). Hence
\[
 \Phi=\int_0^X {u\over Bc}\,dx,\qquad
 \beta=\arcsin\sqrt{u(X)},\qquad
 \Delta\tau=2q\int_0^X(1/c-1)\,dx .
\]
These use only the optical ratio. Multiplying both local radius and spacing reports by the same gain cancels from u. Marking the two fixed areal rims and calibrating Middle still matter. Even a physical common rescaling of both profiles inside, equal to one at the rims, leaves this test blind.

For the first variations e and b of the early coefficient and spacing at fixed radar address, \(\delta u=u(e+2b)\). On the blank \(h=1-r^2,\ dx=dr/h\). Integrate this change times \((2-u)/(2Bc^3)\) for Φ and \(q/c^3\) for Δτ. Add each original integrand at Outer times \(\delta X=v e(v)/(2h(v))\) to restore the fixed radius. Similarly \(\delta\beta=\tan\beta\,[b(v)-v\delta X]\). No measured profile needs differentiation.

## What could fail

Use the synthetic family \(F=1-y^2-2\mu/y,\ N=q\sqrt{F(y)/F(w)},\ dx=dy/(N\sqrt F),\ R=y\). Its zero-mass derivative gives the stated forecast. At \(\mu=10^{-4}\) the changes are +.000039783 and +.000003751. Now multiply R by
\[
 1+5\mu[4(y-w)(v-y)/(v-w)^2]^3 .
\]
At the same radar stations every radial time and spacing stays fixed, as do both rim radii and β. The two changes reverse sign to −.000004224 and −.000001975. Only the interior early returns distinguish these forecasts in the survey. The tests shoot null geodesics in y and compare both signs to the profile calculation. All three chart returns take less than .324, within the [.33 window](pulse_window.md) at reference scheduling. Allow separately for any turnaround, clock or support uncertainty.

For exact launch and Middle calibration, suppose \(u\le1/8,\ u(X)\ge1/32,\ X\le.16\) for both profiles being compared as estimate and truth. Uniform errors ε in u at matched x/X and d in X cost at most \(4.3\epsilon+1.01d\) in bend and \(.184\epsilon+.13d\) in delay per arm, by the displayed derivatives and endpoint arcsine. Include coverage between samples, arm subtraction and detector errors separately. A finite set of stations alone gives no such envelope. Common static geometry, calibrated angular addresses, reciprocal direct light with no turning point, and the physical clock and source identifications remain hypotheses on v4.

Reproduce from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.cone_ray`.
