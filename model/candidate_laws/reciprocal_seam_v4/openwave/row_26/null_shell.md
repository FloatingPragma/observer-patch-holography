# Two radial readings or two shells

**If the central balance holds throughout the exterior at one release, only the mean of two opposite radial readings is missing.** No separate local rest ball or survey of tangential directions is needed. If the central comparison is available on just three enclosing balls, a third direction and observations across a time interval can replace that whole profile. Both conclusions are conditional.

[Finite algebra](NullShell.lean) · [Two-shell targets and control](null_shell.json) · [Calculation](null_shell.py) · [Tests](test_null_shell.py) · [Four routes](four_paths.md)

## What observers must share

Use the [matched spherical trial](pressure_balance.md). D weighs a localized source, C compares the enclosing regions, and Inner and Outer register the rim events, directions and local readings. Repeat on a matched blank. Each observer counts their own continuing written records, including waits, or uses modular flow calibrated to those records. Identify common events by exchanged marks. There is no joint clock to read. A common rest section, calibrated radii, proper intervals and a common metric for the survey, light and freely released test body are physical premises. Test each on the same preparation. Area must be determined independently of entropy.

Use the smooth, untrapped [areal chart](shell_readout.md) on that domain. Take the supplied de Sitter reference with radius one, \(q^2=1-r^2,\ x=1/q\), and the same linear source variation δ at fixed r. Put \(S=\delta(G+3g)\) in matched orthonormal frames and denote its time, mixed radial, radial and equal tangential components by \(A,B,C_r,T\). Its reference value vanishes. The geometric identities for the radial coefficient F and a massive probe initially at rest give

\[
 m=-r\,\delta F/2,\qquad 2\partial_r m=r^2 A,\qquad
 D(r)=-r^2\delta(d^2r/d\tau_{\rm probe}^2)=m+r^3 C_r/2 .
\]

These follow from the spherical metric and geodesic equation. No relation between stress and geometry has been imposed. D(r) is a release statistic, distinct from observer D.

## Shortest version given a central profile

The [weighted entropy](pressure_balance.md) W has \(W_x=\pi E\) on the supplied compact field. Write V for the proper volume response at fixed area, equivalently the converted whole-boundary area loss at fixed volume. Geometry gives \(V_x=4\pi m\). If the central comparison independently establishes \(W_x=\eta V_x\) with the same positive η throughout an interval, then \(m=E/(4\eta)\) is constant there. Thus **A vanishes on that section**.

At each rim use matched opposite radial directions. A local fixed-volume comparison in each of two moving frames gives the contractions below under the [local entropy and area hypotheses](pressure_balance.md), with \(\gamma^2=1+s^2,\ s\ne0\). Alternatively take the two radial light directions with \(\gamma=s=1\) and the optical calibration below.

\[
 P_\pm=\gamma^2 A\ \pm2\gamma s B+s^2 C_r .
\]

Only \(P_++P_-=0\) is needed. The flux cancels even in a changing geometry. Then \(C_r=0\) and **the inward acceleration change is \(E/(4\eta r^2)\)**. If independent reflection symmetry of the *time dependence* forces B to vanish at the event, a single direction suffices. Spherical symmetry alone permits flux. For example, \(A=0,\ B=1,\ C_r=-2\) passes the outgoing light test and fails the incoming one.

The profile premise is strong. Equal means on two shells do not bound a derivative. If the bounds on \(|m-E/(4\eta)|,|\partial_r m|,|(P_++P_-)/2|\) are respectively \(a,b,d\), the error in D is at most \(a+r\gamma^2 b/s^2+r^3d/(2s^2)\) at fixed calibration. The profile has to be proved or controlled between radii. A one-epoch comparison still requires the local clock histories used by each instrument.

## When only two adjoining shells are available

Use [vertex pencils](tetra_probe.md) of light. For direction cosine z to the radial axis, normalize the tangent to unit frequency on the local observer's clock. Compare the proper screen area per solid angle at calibrated affine lengths ℓ and ℓ/2. With \(L=\delta\log(\mathrm{area}/\mathrm{solid\ angle})\), the [short optical expansion](../row_27/beam_optics.md) gives

\[
 Q(z)=\lim_{\ell\to0}-8[L(\ell)-L(\ell/2)]/\ell^2
     = S_{kk}= A+T+2Bz+(C_r-T)z^2 .
\]

The vertex coefficient in log area is \(-\mathrm{Ric}_{kk}/6\) times squared affine length. A parallel beam has a different coefficient. Bound angular, affine, shear and finite-length errors. A changing gain between the two lengths can mimic the signal.

Test zero at three distinct directions, for example \(+1,-1,0\). A third cosine \(1/\sqrt5\) also works on an aligned icosahedron. The quadratic then vanishes in every direction, so \(S=cg\) to first order. Two radial directions alone miss T. Even all directions together miss c.

Require this on a connected **spacetime** neighbourhood of the two shells or establish stationarity separately. The contracted Bianchi identity around a zero reference tensor gives \(\nabla^a S_{ab}=0\), hence c is constant there. On one section the missing time derivative of the flux can spoil this inference. The mixed and radial [spherical identities](shell_readout.md) now give

\[
 \partial_t m=0,\quad m=\mu-c r^3/6,\qquad D(r)=\mu+c r^3/3 .
\]

The chart label t parametrizes the reconstructed patch. Elapsed time is only inferred from the matched local clocks.

For each of two shells i let \(z_i=\int_i r^3 dx/\Delta x_i\). Direct integration gives

\[
 \frac{\delta V_i}{4\pi\Delta x_i}=\mu-c z_i/6 .
\]

The independent paired central balances require \(\eta\,\delta V_i=\Delta W_i=\pi E\Delta x_i\). Since \(z_2>z_1\), equality of the two normalized means forces \(c=0\). Their common value fixes \(\mu=E/(4\eta)\). One shell suffices if c is fixed to zero independently. Lean verifies the finite algebra given the contractions and spherical identities. The smooth reconstruction, differential steps and physical calibrations remain separate premises.

## A prediction and a failing control

At radii 1/4, 3/8 and 1/2 the **outer to inner volume-response ratio must be 1.65448116** for nonzero drive. A common survey gain cancels. The absolute [targets](null_shell.json) for η times the changes are 2.04902031 and 3.39006551 for the wider pulse, twice these for the narrower one. The corresponding measured entries are empty. A ratio alone cannot fix the sign, the strength or the entropy interpretation.

The analytic rival \(c=-32,\ \mu=1+c z_1/6\) has zero optical contractions and the same first normalized mean of one. The second mean is 1.29346 and \(D(1/2)=-0.51133\). The second shell rejects an outward response that passes every light direction and the entire inner comparison.

With exact exterior identities, absolute error ε on each normalized mean costs at most \([1+2(z_1+2r^3)/(z_2-z_1)]\epsilon\) on D. This excludes source, radius and η errors. With uncertain optical zeros, also control the spatial propagation of the residuals and the rate of change of the flux. A bound on the values alone gives no bound on that rate.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.null_shell` from the repository root. The pulse data are from a supplied field preparation. Establish the same-source geometric responses, the material and probe correspondence and the independent normalization before using this for OW-26.
