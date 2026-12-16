# What one timed path can prove about a release

**The two bearings suffice on the earlier two-coefficient family.** On a general stationary spherical exterior even four bearings can miss a reversal of the pull. One timed path, a shell-volume bound and two local entropy bounds suffice without choosing a radial response profile.

[Proof in Lean](OnePath.lean) · [Interval calculation](one_path.py) · [Numerical record](one_path.json) · [Independent ray and release tests](test_one_path.py) · [Alternative with finite errors](three_ceiling.md) · [Two sources and the momentum test](pair_rim.md)

## Short proof for the restricted profile

In units with \(c=\hbar=1\) and blank de Sitter radius one, use \(ds^2=-N^2dT^2+dr^2/F+r^2d\Omega^2\). Compare smooth first right changes δ per unit drive at fixed **areal** radius. The [earlier comparison](crossed_tags.md) assumes
\[
 h=1-r^2,\quad N_0^2=F_0=h,\qquad
 \delta N^2=-2A/r,\qquad \delta F=-2[B+(A-B)r^2]/r .
\]
Fix the irrelevant constant lapse normalization. At the same two stations let p be the change in log launch sine and z the change in log arrival sine minus p. A fixed endpoint gives \(p=-c_1A-c_2B,\ 5z=8A,\ c_2>0\). Independently set \(\mu=E/(4\eta)\) from the source and area calibration. If \(5z=8\mu\) and \(p=-(c_1+c_2)\mu\), first \(A=\mu\), then \(B=\mu\). Thus \(F=N^2\) through first order. A geodesic body [released fully at rest](rest_launch.md) has \(\ddot r=-F\partial_r\log N\) on its own proper clock. Consequently
\[
 \boxed{\delta\ddot r=-\tfrac12\partial_r(-2\mu/r)=-\mu/r^2 .}
\]
This is the change from the blank. It predicts one quarter of the extra inward acceleration at twice the radius. `bearings` checks the algebra including the differentiated geodesic equation. The radial form is a strong prior. The next test removes it.

## 2a · Three local marks at each end

* **Source.** On the [signed v4 preparation](mark_dates.md), C and D can recover the energy moment E at either of two fixed appointments, using local colour counts and sign products on matched copies. Use the same labels, source, common support and drive convention throughout. The [opposite pilot transmissions](mark_crossing.md) recover the unweighted cost. The earlier and later pulses have the same cost and different E. The supplied clock origin and stride matter.
* **Light.** Inner X at \(u=1/4\) and Outer Y at \(v=1/2\) keep a surveyed separation of .131412 radians. Aim at the same receiver in each preparation. The blank launch sine s is 1/4. X sends twice and receives once at local marks a,b,c. Y sends independently and receives twice at d,e,f. Use the [three tags](CrossedTags.lean), recording waits on each station's own clock. Keep misses, identify the same direct path, and control station motion, latency, axis errors, refraction and rate drift. With reciprocal static travel and affine clocks,
\[
 k_{\rm clk}=(f-e)/(b-a),\qquad H=[c-a+(e-d)/k_{\rm clk}]/2,\qquad R=\delta\log(H/s).
\]
  H gives X's one-way proper interval up to a gain that must stay fixed across preparations. Both clock offsets cancel. Sending at −.1684, −.1664 and −.1674 in the **reference calculation** permits a flight of .29817235 with .0002 margin on all four guarded apertures. The [window check](test_one_path.py) uses the support inequalities directly. It establishes no timing resolution.
* **Space.** Independently bound the change of proper volume between those same areal rims on a static slice. With \(q=\sqrt h,\ Z=1/q(v)-1/q(u)\), form \(S=\delta V_{\rm shell}/(4\pi Z)\). The [difference of two enclosing entropy balances](shell_readout.md) would give \(S=\mu\) if the field and area identifications hold. It suffices to bound the Inner weighted residual by the Outer one. Do not infer the measured volume from E.

## 2b · What would settle the comparison

Use one smooth stationary spherical geometry for the clocks, light, volumes and probe motion. Require the two fixed-volume entropy signs below on the same empty collar, with the blank and drives matched. Then
\[
 \boxed{S\le\mu,\qquad R\ge C\mu,\quad C=6.1664065937\ldots
 \quad\Longrightarrow\quad -r^2\delta\ddot r=\mu\quad(u\le r\le v).}
\]
C uses only the blank. Here are the **targets**, before any geometric data. The source column uses the finite N=960 quadrature. Its identification with the energy in the continuum entropy formula requires an independent clock, field and refinement comparison.

| Pulse | Simulated E | Required \(\eta R\) at equality |
|---|---:|---:|
| Wide | 13.81219 | 21.29290 |
| Narrow | 25.56284 | 39.40772 |
| Earlier | 12.94893 | 19.96209 |
| Later | 14.67546 | 22.62371 |

The last two predict the ratio 17/15 at any common finite positive η. With an independently measured S, equality \(R=CS>0\) would already force the shape with strength S. Using that value to set η would fit the strength. A [separate blank calibration](shell_scale.md) is needed. For example, **if** every rim uses one [ordered bounded area survey](area_order.md) with the stated four-mode balance, its numerical lower limit \(\eta\gtrsim45.7283\) gives \(1/(4\eta)\lesssim .0054671\) and \(R_{\rm wide}\lesssim .46564\) in that convention. Every larger η remains possible. Those detector assumptions are additional.

The v4 measurements establish the source comparison in the specified apparatus. The common physical metric, entropy signs, spatial and timed responses and area coefficient are open. Neither the assumed vacuum geometry nor a fixed transmission count discharges them. To infer a force between masses, identify E with the source's energy in its rest frame and establish the common free-fall response for independently weighed test bodies. The pulse moment alone does not make that identification.

## Proof without a radial profile

Put \(m=-r\delta F/2,\ n=\delta\log N,\ g=1/(rh),\ y=n-n(u)+gm,\ \alpha=g(u)/3=64/45,\ Q=y+\alpha m\). Then \(S=\int\nu m\,dr\) with \(\nu=r/(Zh^{3/2})\). Differentiating the geodesic response gives
\[
 D=-r^2\delta\ddot r=r^2h n'+2r^2m/h
 =m+r^2h[Q'-(g+\alpha)m'].
\]

**Two local inequalities.** Use matched geodesic balls with time directions \(e_0\) and \(U=2e_0+\sqrt3 e_r\). Let b be the first right change in matter entropy plus η times the whole boundary area at fixed proper volume, divided by \(4\pi\ell^4/15\) in the shrinking-ball limit. Take the drive derivative first. Require matched unit frames, common vacuum subtraction, negligible leading matter term and controlled remainders. The [small-ball identity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L126-L160) and [static curvature calculation](three_rims.md#2b--the-implication) give
\[
 b_0=-2\eta m'/r^2,\qquad b_U=-2\eta[4m'/r^2+3(D-m)/r^3].
\]
Assume both are nonpositive throughout, as would follow from [attained physical ceilings](SteadyBounds.lean). This gives \(m'\ge0,\ 3y'+gm'\ge0\). Since \(g\le3\alpha\) in the band, \(Q'\ge0\). Equality was never required.

**The two light readings.** An outward null geodesic has \(\lambda=us/N(u)\), \(P_t=1-\lambda^2 N^2/r^2\) and
\[
 T'=1/(N\sqrt{F P_t}),\qquad \Phi'=\lambda N/(r^2\sqrt{F P_t}).
\]
Use blank \(k=\lambda_0^2=1/240,\ P=1-kh/r^2,\ \theta=k/r^3=(1-P)g\). Let \(\phi=1/(d h\sqrt P),\ \omega=1/(w r^2 P^{3/2})\), normalized to unit integral on the band. Differentiating at fixed endpoint azimuth gives
\[
 \delta\log s=\int\omega(\theta m-y)\,dr,\qquad
 \delta\log H=\int\phi[(1+P)gm-y]\,dr.
\]
For the second equation vary travel time minus \(\lambda_0\) times azimuth. The initial dependence on the changing aim cancels since \(\partial_\lambda T=\lambda\partial_\lambda\Phi\). Include X's lapse when converting to proper time.

**The sign that forces equality.** Put \(L=\phi[(1+P)g+\alpha]-\omega(\theta+\alpha)\), \(C=\int L\,dr\). Subtraction gives
\[
 R-CS=\int(L-C\nu)m\,dr+\int(\omega-\phi)Q\,dr .
\]
Each weight difference integrates to zero and crosses from positive to negative once. Indeed \(x=h/r^2\) decreases from 15 to 3 and \(\omega/\phi=(d/w)x/P\). With \(t=\sqrt{x/P}\),
\[
 L/\nu=Z\{t[(1+P)g+\alpha]/d-t^3(\theta+\alpha)/w\}.
\]
[Interval arithmetic](one_path.py) bounds its x derivative above .1 over 512 closed subintervals and gives \(6.16640658<C<6.16640660\). To reproduce the constants put \(l=\sqrt P,\ z=rl\). Primitives for the two unnormalized densities are \(\operatorname{atanh} z,\ -1/[(1+k)z]\). For the terms in C take the endpoint increment of \(l/h+2(\operatorname{atanh}l-l)\) divided by d, less the increment of \(-[(1+k)/l+l]/k\) divided by w.

Subtract m or Q at its respective crossing. Each integrand is now nonpositive by monotonicity. Thus \(C\mu\le R\le CS\le C\mu\). Continuity forces both profiles constant, so \(m=S=\mu,\ D=m\) at every surveyed radius. [Lean](OnePath.lean) checks the sign implication, signed integrals via primitives and release from these relations. The optical reduction and interval bounds are separate. With \(S\le\mu+e_S,\ R\ge C\mu-e_R\), the total deficit is at most \(Ce_S+e_R\) for exact local signs. Include uncertainty of μ in those errors. The same deficit bounds the following observable.

## What finite precision buys

Observers can forecast a **mean absolute error**, so opposite discrepancies cannot cancel. For \(x=(r-u)/(v-u)\), set \(w_*=6x(1-x)/(v-u)\). Keep the exact local signs. With \(\Delta=CS-R\),
\[
 \boxed{\int_u^v w_*\,|D-S|\,dr\le 7.1\,\Delta.}
\]
For example a deficit at most \(0.001S\), \(S>0\), implies a weighted mean absolute strength discrepancy of at most 0.71% of S. This is an instrument target. For comparison to μ add \(|S-\mu|\) to the bound. Concentrating a clock change near one radius can still defeat a pointwise guarantee.

To verify it, let A and B be the primitives of \(L-C\nu\) and \(\omega-\phi\) starting at u. They vanish at v. Integration by parts gives \(\Delta=\int A m'+B Q'\,dr\). Let V and W be the cumulative probabilities of \(\nu,w_*\), so \(W=3x^2-2x^3\). A unit upward step in m at r contributes \(W(1-V)+(1-W)V\) to the mean absolute deviation from its own shell mean. Integrating steps against \(m'\) bounds the deviation for every rising m by the triangle inequality. For D the two coefficients multiplying \(m',Q'\) in the error bound are therefore
\[
 W(1-V)+(1-W)V+w_*r^2h(g+\alpha),\qquad w_*r^2h .
\]
They are bounded by \(7.1A,7.1B\), respectively. The [interval check](one_path.py) uses 512 closed radial cells. A is concave in V and B is concave in the cumulative probability of \(\phi\), by the two decreasing ratios above. On each half of the band the chord from the nearer rim to the farther cell edge gives a lower bound. Divide both sides by distance to the nearer rim, using the continuous limits there. [Narrow changes at Outer](test_one_path.py) reach a ratio above 6.9.

For uncertainty on individual releases, [two grazing passages](three_ceiling.md) give a different, uniform bound under their own entropy signs.

## Two ways to fool the endpoints

1. **Omit the entropy signs.** Start from \(F=N^2=h-2t/x\) in original radius x, with \(h=1-x^2\). Multiply the metric by \(e^{2t\psi(x)}\), so areal radius becomes \(x e^{t\psi(x)}\). For midpoint \(w_*=3/8\) and half-width b set
\[
 j=(1-((x-w_*)/b)^2)^4,\qquad
 \psi=\frac{b^2 q(x)j'(x)}{4q(w_*)(1-2w_*^2)x^2}.
\]
Both rims and their proper clocks are unchanged. All null paths between them keep their directions and times by conformal invariance. The added shell-volume slope is \(12\pi\int x^2\psi/q\,dx=0\). But the [change at fixed areal radius](collar_area.md) adds \(r^2(1-2r^2)\psi'+2r^3\psi\) to D. Middle reads **−1 instead of +1**. The m profile rises and falls, violating the rest sign.

2. **Keep the signs but omit travel time.** Compare two fixed-azimuth paths with blank squared impacts k and 2k. Set \(x=4r-1,\ f=1-(1-x)^6,\ j=1-(1+5x)(1-x)^5\). Take
\[
 m=1+a+f/10+d_1x^6,\qquad y=g(u)(1+a)+b_1 f+c_1 j.
\]
Solve the four linear equations fixing S at 1, both launch slopes at their unit predictions and \(y(v)-g(v)m(v)=8/5\). The last equation fixes both incidence slopes. The [validated integrals and linear solve](one_path.py) give \((a,b_1,c_1,d_1)\simeq(-.119381,.121070,.719067,.143423)\). Both \(m',y'\ge0\), sufficient for every radial boost sign. The metric exists by setting \(n=y-gm,\ \delta F=-2m/r\). Yet D goes from .45087 at Inner to −.59703 at Outer. The timed comparison gives **5.94321**, below 6.16641. Independent shooting at fixed azimuth checks all four angles and the time difference.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.one_path` from the research repository root.
