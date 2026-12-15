# Can the observers test the tide using only the first arrivals?

**Yes, on a calibrated spherical patch.** Three directions of very short flights recover the change of the light cone. A weighted average over an open band then measures the angular tidal curvature without a scalar propagation equation. Reassigning clock and position labels together gives zero. The [linear guide currents](field_front.md) also give zero if their comparison carries the regular metric front. This would fail the [two-rim prediction](../row_26/sky_tide.md) for a positive mass with inverse-square attraction.

[Geometry controls](cone_front.json) · [Weights](cone_front.py) · [Tests](test_cone_front.py) · [Local identities in Lean](ConeFront.lean) · [Causal order and volume](../row_26/order_area.md)

## 2a · The comparison requires shared event labels

C, Inner, Middle, Outer and their neighbouring receivers mark send and reception events on their **own** records. Use the calibrated [blank chart](pulse_window.md) throughout the comparison. At many positions and times take flights with blank directions tangent to a sphere, radially outward and radially inward. Identify the local leading arrival separately from a later scattered signal. Compare matched launches on the blank and loaded arms. Check the limit of short distances, retaining failed detections. One can use single-direction travel intervals only with a checked local correspondence of the clocks.

Use \(x=\operatorname{atanh}r,\ T=\log(2m\sqrt{1-r^2})\) in the blank. The reference distance used for the flight ratio is \(d\ell^2=dx^2+\sinh^2x\,d\Omega^2\). Compare \(v=d\ell/dT\) in this chart across neighbouring events, using each receiver's recorded tags converted to common labels. Recalibrating a separate orthonormal frame around every measured ray would just return unit speed. No universal tick or global simultaneous section is assumed.

This implements the distinction in the [causal reconstruction theorem](https://arxiv.org/abs/1102.0936). In spacetime dimension above two, under the distinguishing hypotheses there, full causal structure fixes the conformal geometry. Finite precedence data alone do not give the smooth cone, the correspondence or the missing unit of volume. Here spherical symmetry allows a local first-order test.

## 2b · Three directions, one curvature average

Divide a smooth spherical metric by its squared physical areal radius. The result is a product of the unit two-sphere with a radial metric h. In the reference labels write
\[
 h=B[-dT^2+dx^2+\epsilon(a\,dT^2+2c\,dTdx+d\,dx^2)],\qquad
 B=\operatorname{csch}^2 x,\quad A=\coth x .
\]
Here d is a coefficient and ε the perturbation strength. For the blank direction cosine \(\mu=dx/d\ell\), the null condition gives \(j_\mu=-2\delta v=a+2\mu c+\mu^2d\). Thus
\[
 a=j_0,\qquad c=(j_+-j_-)/4,\qquad d=(j_++j_-)/2-j_0.
\]
A maximum input error e costs at most \(e,e/2,2e\) respectively. A multiple of \((\mu-\mu_1)(\mu-\mu_2)\) hides from any two directional readings. This minimality concerns one scalar speed per direction with arbitrary a,c,d. [ConeFront.lean](ConeFront.lean) checks the inversion, error bound, missed direction and derivative for a differentiable extension at zero. The one-sided formula follows from the same first-order expansion.

Let K denote the Gaussian curvature of h. In the product, the angular sectional curvature is one, angular Ricci one and the scalar curvature \(2(K+1)\). Restoring the conformal factor yields \(3C_{\theta\phi\theta\phi}=(K+1)/R^2\) in an orthonormal angular pair with physical areal radius R. The blank has \(K=-1\). Differentiating the two-dimensional conformal curvature formula gives
\[
 2B\,\delta K=a_{xx}-2c_{Tx}+d_{TT}+A(2c_T-a_x-d_x)+2Bd.
\]
Thus \(3H\delta C_{\theta\phi\theta\phi}=B\delta K\) for \(H=1-r^2\). This yields the geometric quantity used by the [two-rim calculation](../row_26/sky_tide.md) even when the signal within the cone fails the scalar test. Indeed, with \(L=\operatorname{csch}x\), the same W satisfies
\[
 2W=[L(a_x-2c_T-Ad)]_{x_u}^{x_v}
      +(\partial_T^2-1)\int_{x_u}^{x_v} Ld\,dx .
\]
For \(d=0\) only rim information enters this formula. For general d a survey of the interior is necessary.

**No numerical derivatives of observed speeds are needed.** Use a nonnegative normalized window ρ in T,x, compact with zero value and slope at its edges. To test the mean of \(r^3\delta C_{\theta\phi\theta\phi}/2=r\,\delta K/6\), put \(f=\rho r/(12B)\). Integrate by parts to obtain a linear reading
\[
 \int dT\,dx\,[a(f_{xx}+Af_x-Bf)-2c(f_{Tx}+Af_T)+d(f_{TT}+Af_x+Bf)] .
\]
For a constant spherical vacuum mass M with the predicted clock and radial profiles, the answer is M. A single mean does not establish the pointwise profile. Agreement on all smaller windows does, given continuity. For the full W one can also smooth the two radial endpoints and the time window of its integral.

## Calibration before any claim

Use the band \(1/4<r<1/2,\ |T|<.05\). Each normalized window is proportional to \((1-z^2)^2\) for rescaled coordinate \(z\in[-1,1]\). The numerical controls give

| Supplied first variation | Recovered mean |
|---|---:|
| Unit mass, \(a=d=2/(rH),\ c=0\) | 1 |
| Smooth joint relabelling of T and x | 0 |
| Conformal change | 0 |
| \(a=1,\ d=-1,\ c=0\), both radial flights unchanged | −.063494 |
| \(a=0,\ d=1,\ c=\pm1/2\), tangential and one radial flight unchanged | +.063494 |

The 96-point product rule has absolute weight 27.34. Thus a uniform input error e in the three j readings costs about 27.34e in that discrete sum, in addition to quadrature and limiting errors. Halving the time window raises the weight to 107.08. Short clock histories make a tide especially hard to resolve.

The [front test](field_front.md) explains why a source-independent free field comparison would give zero under regular propagation in the **same** geometry. It requires all the relevant local comparisons across the leading arrival. The current construction specifies the event weights through a calibrated field readout. It does not establish that the observers can physically send and receive these very flights on the signed launch. A different probe must establish this identification independently.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.cone_front` from the repository root.
