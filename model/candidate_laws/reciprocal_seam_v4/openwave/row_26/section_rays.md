# What one shell and a grazing ray tell the observers

**One volume change and the mean bend of light across the same shell predict the mean change of free fall.** With two extra radial directions at each radius the observers can recover the whole profile on one release section. The geometry may change during flight. The argument uses no exterior field equation. Its inputs have yet to be established on one v4 source.

[Controls and targets](section_rays.json) · [Calculation](section_rays.py) · [Independent connection check](test_section_rays.py) · [Tests](test_section_inference.py) · [Finite algebra in Lean](OneSection.lean) · [Four routes](four_paths.md)

## 2a · What to keep

D weighs the [compact source](incoming.md). C measures the [weighted regional entropy difference](pressure_balance.md) ΔW between two enclosing spheres. Inner and Outer survey the shell on a section the observers independently identify as at rest. At each chosen radius r arrange a passing ray tangent to that sphere at its intersection with the section. Nearby receivers report their areal radii and angular positions Φ on the passing ray. Repeat on a blank. Choose the orientation, radii and weights before looking at the response. Recover a local bend \(B=d^2r/d\Phi^2\) from the three radii at angular positions \(-h,0,h\) with a bound on the small-step error. Matched copies may supply different receptions.

Use each observer's continuing written records including waits, or modular intervals calibrated to those records. Identify the emission, passages and release by exchanged marks. A shared rest section needs its own verification. It cannot be selected by equating the record numbers of different observers. If the analysis uses frequency, each receiver counts wave crests against its own clock, with the same calibration on drive and blank.

## 2b · Two numbers for a shell

Assume a smooth, spherical, untrapped local geometry common to the survey, light and a freely released massive probe. Use the [areal chart](shell_readout.md) \(ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2\) with \(q^2=1-r^2\), \(N_0=q,\ F_0=q^2\) on the **supplied** unit de Sitter blank. The label t is a coordinate. Take the drive derivative δ at matched r. Define

\[
 m=-r\,\delta F/2,\qquad
 D(r)=-r^2\,\delta(d^2 r/d\tau_{\rm probe}^2),\qquad
 x=1/q,\qquad \langle f\rangle=\frac{\int_u^v f\,dx}{x(v)-x(u)} .
\]

D(r) is distinct from the observer D. The following two comparisons have independent instruments.

* The change of proper shell volume at fixed rims gives \(M=\delta V/(4\pi\Delta x)=\langle m\rangle\) by differentiating \(4\pi r^2/\sqrt F\). The [fixed-volume area test](shell_readout.md) is an alternative with its stated conversion.
* Keep just the change in bend, \(P(r)=-\delta B\). At a [tangency](crossing_rays.md) the radial geodesic equations give \(B=rF-r^2 F\partial_r\log N\) and \(d^2r/d\tau_{\rm probe}^2=-F\partial_r\log N\). Hence \(P=D+2m\).

Therefore
\[
 \boxed{\langle D\rangle=\langle P\rangle-2M.}
\]
Uniform sampling in x supplies the mean. Include missed trials, sampling error, radius and angle calibration, finite differences and transfer of proper clocks. With exact calibration the inference costs at most the absolute error on the bend mean plus twice that on M. A mean leaves local variation unresolved.

**Holographic test.** With a separately fixed [area coefficient](shell_scale.md) η, the compact field gives \(T=\Delta W/(4\pi\eta\Delta x)=E/(4\eta)\). The minimal two comparisons for this mean are **\(M=T\)** and **\(\langle P\rangle=3T\)**. The first is the paired entropy balance. The second tests the missing contribution to release. If both hold, the predicted mean is T. With no η, the comparison \(\langle P\rangle=3M\) still has content, but it cannot fix the coupling. Inferring M from entropy before checking the balance would assume a premise.

## The whole profile at one release

A directional test lets the observers replace a second shell and the [spacetime vacuum test](null_shell.md) by a survey of the same section. This requires more information than a mean. For radial direction cosine z take a unit-frequency null tangent k in the local fixed-radius frame. Resolve the length of a vertex pencil along the screen axis perpendicular to its radial plane. With ℓ affine length in this normalization and L the drive change in log proper length per launch angle, set

\[
 J(z)=-8\lim_{\ell\to0}\frac{L(\ell)-L(\ell/2)}{\ell^2}.
\]

The Jacobi equation gives \(J=\delta R_{k\perp k\perp}\) because the length per angle is \(\ell(1-\ell^2 R_{k\perp k\perp}/6+\cdots)\). A scalar transmission gain does not measure this length. Spherical symmetry gives equivalent screen axes on radial rays. The [connection calculation](test_section_rays.py) yields

\[
 J(z)=\frac{D+2m}{r^3}+\frac{2z\,\partial_t m}{q^2r^2}
       -z^2 K,\qquad K=-r\,\partial_r(m/r^3).
\]

Thus **\(r^3J(0)=P\)**. Either keep the tangent track and the two opposed radial lengths, or extract J(0) from the two radial directions and any third cosine with \(z^2\ne1\). For instance \(1/\sqrt5\) works with a calibrated icosahedral frame. Only the mean of the opposite radial values enters \(K=J(0)-[J(1)+J(-1)]/2\). The unknown time change cancels.

On a connected interval let \(H(r)=\int_u^r K(s)\,ds/s\). Direct integration gives

\[
 C=\frac{M+\langle r^3 H\rangle}{\langle r^3\rangle},
 \quad m=r^3(C-H),\quad
 D=P-2r^3(C-H).
\]

[Lean](OneSection.lean) verifies the finite interpolation, uniqueness and weighted identities with the primitive and sums supplied. A finite grid needs a bound between samples. The smooth geometric input and the observer correspondence remain independent.

**Sufficient readings.** Verify \(M=T,\ P=3T\) and \(J(1)+J(-1)=0\) throughout the band, with the first equality required once. Then \(K=3T/r^3\), so \(m=T+\lambda r^3\). The shell forces \(\lambda=0\). Thus \(D=T\) at every covered radius. For positive T the probe's initial inward acceleration change is \(T/r^2\). Compare another source strength and hold out another radius or reception for prediction. A stationary source and dynamical releases must both be identified before claiming the row.

**Error bound.** With T and radii exact let a bound the absolute error in M relative to T, b that of P relative to 3T, and d the magnitude of \(r^3[J(1)+J(-1)]/2\). The variation of \((m-T)/r^3\) is bounded by integrating \((b+d)/r^4\). Its mean with weights \(r^3 dx\) has magnitude at most \(a/\langle r^3\rangle\). Consequently
\[
 |D-T|\le b+2r^3\left(\frac{a}{\langle r^3\rangle}+
               \frac{b+d}{3}(u^{-3}-v^{-3})\right).
\]
Allow for source and η errors in a and b and in the final comparison.

**Why the independent shell matters.** In the prescribed family \(N^2=F=q^2-2\epsilon(1+\lambda r^3)/r\), every λ gives exactly the same first-order J in every direction. Yet at r=1/2 the release coefficients are +1, 0 and −1 for λ equal to 0, 4 and 8. All three have P=3. M separates them. A calibration which returns the same shell change in these controls cannot complete the inference.

## A clock check on the same turn

If the local frequencies ω are also available, define \(W=d^2\log\omega/d\Phi^2\) along the ray at the turn. The first derivative vanishes there. The [frequency equation](crossing_rays.md) gives \(W=-B\partial_r\log N\) even with time dependence. Thus \(D_{\rm full}=r^2F\partial_r\log N=-rBW/(B+rW)\) for a nondegenerate turn. Around \(B_0=r,\ W_0=r^2/q^2\),

\[
 D=-r^4\delta B-rq^4\delta W .
\]

This local alternative uses angular positions and frequency ratios. It needs no affine ruler. The same observer clocks must support those ratios. Constant clock factors at each matched angular sample cancel in the log difference. Changed receivers, moving stations or changes in their gains need a separate calibration.

### Hold out both readings for OW-27

With P from the track and m reconstructed from the shell and directional survey, predict two **unused** readings at the tangent. Let θ be the local bearing from the outward radial axis. Since \(B=-r\sqrt F\,d\theta/d\Phi\), the change in the bearing slope and the frequency curvature must satisfy

\[
 U=\delta(d\theta/d\Phi)=\frac{P-m/q^2}{rq},
 \qquad \delta W=P/r-2U/q.
\]

For the second equality differentiate conservation of \(r\omega\sin\theta\) twice. This also shows why the two channels cannot count as two independent fits. Under \(P=3T,\ m=T\), the predicted \(\delta W/T\) is **−1012/225** at 1/4 and **−26/9** at 1/2. A short tagged train should give the corresponding clock ratio and change of bearing on the same path, with the finite angular corrections bounded. The receipt uses predictions at the outer rim of each band conditional on the pointwise test. A band mean alone cannot make them.

## Controls and next measurement

On five [prescribed geometries](crossing_rays.py), eight quadrature nodes in 1/4 to 3/8, drive ±.0001 and angle ±.001, the shell estimate differs from the direct timelike average on those nodes by less than .000002. The independent frequency calculation differs locally by less than .000002. The mean coefficients include 1, 0 and −.747714. These are instrument checks. The [scalar targets](section_rays.json) require η times the bend mean to be **10.65162** and **21.30325** for the two widths. Both geometric measurement columns remain empty.

The [local entropy comparison at H](temporal_edge.md) supplies a calibrated information change. Test an independent geometric survey on the same material before transferring that reading to the scalar regions. Using its gain as a proper length would fail to address the [reciprocity control](../row_27/tag_triangle.md). A radial length or bend prediction for OW-27 must still be tested against the required light readings.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.section_rays` from the repository root.
