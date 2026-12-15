# Which part of the gravitational response is visible in the shape of a light beam?

**On a static spherical band with measured spatial response m = M, a beam shape at each radius and one clock ratio suffice to decide inverse-square release.** The shape fixes all but one constant. The clock ratio fixes that constant. Two geometries with the same spatial response and the same clock ratio can predict **opposite changes in initial acceleration** at the inner rim.

[Physical balance](physical_balance.md) · [Two terminal angles](radial_beam.md) · [Source and control values](optical_balance.json) · [Calculation](optical_balance.py) · [Direct metric check](test_optical_identity.py) · [Controls and errors](test_optical_balance.py) · [Finite proof](OpticalBalance.lean)

## 2a · The shortest comparison with the prepared source

On the [nine-holder experiment](flag_history.md), G compares one yes or no answer at local marks 1 and 3, B at 3 and 5, counting waits. The clock origins are tied to the release before DG. Do **not** record a third answer between these marks. Let p be the disagreement rate in either region. At the reference the first variation of the logical class entropy is \( \delta S=(6/5)\ln(3)\,\delta p\). This follows from the measured histories and the specified class register. Independent [phase tags](source_variation.md) give the same variation. These are follow-up calculations on prepared copies of Level 202 radius 3000, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.

**One conditional test covers both proper volume and proper area.** Fix the positive coefficient η independently. On the same region use the calibrated [signed scalar returns](proper_trace.md) with a Dirichlet wall. Under the coverage, timing, smoothness and refinement assumptions there, fixed volume **and** first-order balance \(\eta\,\delta A+\delta S=0\) are equivalent to the single equality

\[
 \boxed{\quad\eta\lim_{s\downarrow0}s\,\delta H_D(s)
            =\frac{3\ln3}{40\pi}\,\delta p.\quad}
\]

Indeed \(s\delta H_D=\delta V/[(4\pi)^{3/2}\sqrt s]-\delta A/(16\pi)+O(\sqrt s)\). Finiteness forces \(\delta V=0\). The value then fixes the full area derivative. Use drive derivatives before the small-width limit. A moving volume instead requires projecting onto a realizable fixed-volume direction as in the [two-drive test](matched_sources.md). The [rim survey](rim_balance.md) gives a second instrument for both coefficients.

On the opposite drive, per unit dial, the required readings are

| Region | Predicted δS from the flags | Required η δA at fixed V | Required η lim s δH_D |
|---|---:|---:|---:|
| GHI | −.00244084 | +.00244084 | −.0000485590 |
| BFA | +.00244084 | −.00244084 | +.0000485590 |

The one-end controls require exactly one zero each. A nonzero derivative would exclude fixed physical geometry **if** the proper regions, including their boundaries, are identified by the same geometric rule. Deforming a wall in unchanged space can also change its area. A physical small-ball conclusion needs a calibrated geodesic ball family, the matter entropy dictionary and the [small-ball assumptions](short_proof.md). Changing source weights in a [partial wave survey](visible_modes.md) cannot discharge those premises. No proper response appears in this receipt.

## 2b · From a spatial profile to a release

This is a **separate** conditional test on enclosing balls around one compact source with stationary exterior throughout the survey. Repeating the triple entropy number at every radius would not supply that profile. Let D's independently measured rest energy of the source be E, take \(c=\hbar=1\), and fix the [area coefficient](shell_scale.md) η independently of the gravitational reading. Use a smooth static untrapped band \(0<u\le r\le v<1\), where r is areal radius in reference horizon units. The unit de Sitter reference is supplied. Assume the surveys, light and released massive probe all use the same geometry
\[
 ds^2=-N^2dt^2+dr^2/F+r^2d\Omega^2,\qquad N_0^2=F_0=q^2=1-r^2.
\]
The coordinate t labels the static chart. Each observer counts its own continuing records, or calibrated modular intervals, between identified events. Only intervals and their comparisons enter. Let δ be the source variation at equal surveyed r. Put
\[
 m=-r\,\delta F/2,\quad n=\delta\log N,\quad y=1/q,\quad M=E/(4\eta).
\]
Here E is the increment of static energy per unit drive in the [compact-source convention](shell_readout.md). For the enclosing balls set \(W=r\delta S_r/(2q)\) using their fixed-volume matter entropy variation, with the rim displacement included. With \(V\) the enclosed proper volume, differentiating \(V'=4\pi r^2/\sqrt F\) gives \((\delta V)_y=4\pi m\). Thus [central balance](shell_readout.md) \(\eta(\delta V)_y=W_y\) and the compact-source identity \(W_y=\pi E\) would give \(m=M\) throughout the band. Both require independent premises. One total shell volume gives only a mean.

For a probe freely released from rest use its own proper time τ. Its radial geodesic equation at release gives
\[
 D(r)=-r^2\,\delta\left(d^2r/d\tau^2\right)
     =r^2\delta(F\partial_r\log N)=r^2q^2 n'+2r^2 m/q^2.
\]
D(r) denotes a reading, distinct from the observer D. Reference subtraction removes the outward background term.

### Two comparisons independent of a release measurement

1. **Beam shape.** At each r a resting emitter launches a tangential ray with equal small angular offsets in two perpendicular directions. One lies along the radius and the other along the sphere. On matched nearby transverse screens compare the separations per unit launch angle \(J_r,J_t\). Use the same ray, orthonormal axes, corrected perspective and a common calibrated short range s. Take the narrow-angle limit first. Define \(H=\lim_{s\to0}\delta\log(J_r/J_t)/s^2\). Common screen magnification cancels. Unequal changes of the two axis gains can fake this reading. Swap the axes and repeat on the blank. See the [four-bearing check](../row_27/sky_shape.md).
2. **One relative rate.** On Inner and Outer compare the local proper intervals between the same two wavecrests, correcting all delays. The change of log outer to inner interval is \(b=n(v)-n(u)\). Equivalently a nonradial ray seen by both stations gives \(b=\delta\log[v\sin\theta_v/(u\sin\theta_u)]\) with θ measured from the radial direction, since \(r\sin\theta/N\) is constant along it. Surveyed radii and stationary propagation are essential. No common clock origin is used.

**Claim.** Given \(m=M\) on this band, the full reading \(D(r)=M\) throughout is equivalent to
\[
 \boxed{ H(r)=M/r^3\quad\hbox{throughout},\qquad
 b=M\left[\frac{1}{u q_u^2}-\frac{1}{v q_v^2}\right]\quad\hbox{once}. }
\]
This predicts the additional inward acceleration \(E/(4\eta r^2)\) on the stated test-mass domain. The factor \(1/(4\eta)\) acquires predictive strength only when the physical energy, length and area units and the gain are established independently.

### Proof

The spatial projections of null rays have optical metric \(d\chi^2+B^2d\Omega^2\), with \(d\chi=dr/(N\sqrt F)\), \(B=r/N\). The two sectional curvatures are \(K_t=(1-B_\chi^2)/B^2,\ K_r=-B_{\chi\chi}/B\). The separation equation \(J_i''+K_iJ_i=0\) in optical distance ℓ, with initial values 0 and 1, gives \(J_i=\ell-K_i\ell^3/6+O(\ell^4)\). Both blank curvatures are −1. At reference \(s=q\ell+o(\ell)\), so changes to the common distance conversion drop out and \(H=\delta(K_t-K_r)/(6q^2)\).

Set \(A=F(\log N)'\). Direct substitution gives
\[
 \frac{K_t-K_r}{N^2}
 =\frac{1-F}{r^2}+\frac{F'}{2r}+\frac{A}{r}-A'
    -\frac{A}{F}\left(A-\frac{F'}2\right).
\]
For arbitrary radial response write
\[
 a=m-M,\quad Z=n+\frac{M}{r q^2},\quad
 \mathcal E=\frac{q(D-M)}{r^3}+\frac{(1-2r^2)a}{r^3 q}.
\]
Differentiate the displayed curvature formula at \(A_0=-r\), substitute \(\delta F=-2m/r,\ \delta A=D/r^2\) and collect the derivative of a into \(\mathcal E'\). This gives
\[
 \mathcal E'=-\frac{6q}{r}(H-M/r^3)-\frac{a}{r^2q^3},
 \qquad Z'=\frac{r}{q^3}\mathcal E-\frac{a}{r^2 q^4}.
\]
The [independent calculation](test_optical_identity.py) starts from the optical Christoffel symbols and the physical release equation. It checks both identities for arbitrary smooth m and n. A spacetime conformal rescaling, with the areal radius restored, has zero shape response and can change m.

For \(a=0\) the shape criterion makes \(\mathcal E=C\) constant. Since \(y'=r/q^3\), the endpoint residual is \(Z(v)-Z(u)=C[y(v)-y(u)]\). The rate criterion sets it to zero. Strict increase gives \(C=0\), hence \(D=M\). Conversely \(D=M\) sets \(\mathcal E=0\) and both conditions follow. The [Lean proof](OpticalBalance.lean) checks the finite step after integration and the two-radius obstruction below. This proof uses geodesic kinematics, without inserting an exterior gravitational field equation.

### Why both comparisons matter

* Shape alone leaves \(Z=c+C y\) and \(D=M+C r^3/q\). A constant time-unit change affects c alone.
* With isotropic optical response \(H=0\), integration gives \(Z=c+C y+2M/r\) and \(D=M+C r^3/q-2M q^2\). Matching the endpoint ratio fixes C, yet \(D=M\) at two distinct radii would require \(C=2M(q/r)^3\) at both, impossible for nonzero M.

For \(u=1/4,\ v=1/2\), per unit M, both the target and the isotropic control give \(b=1.6\). Their additional **inward** readings at the two rims are respectively (16, 4) and (−5.528, 16.944). The blank acceleration is outward at +r. Both actual motions can still be outward for sufficiently small drives. These numbers are derivatives on analytic controls. No v4 acceleration or curvature measurement is assumed. The ambiguity already exists with the correct spatial profile.

### Uncertainties and limits

For uniform bounds \(e_m\ge|a|,\ e_H\ge|H-M/r^3|\) and \(e_Z\ge|Z(v)-Z(u)|\), the second identity bounds the y-weighted mean of \(\mathcal E\). The first bounds its oscillation. Thus
\[
 |\mathcal E(r)|\le
 \frac{e_Z+e_m\int_u^v dr/(r^2 q^4)}{y(v)-y(u)}
 +6e_H\int_u^v q\,dr/r+e_m\int_u^v dr/(r^2 q^3),
 \qquad |D-M|\le\frac{r^3}{q}|\mathcal E|+\frac{|1-2r^2|}{q^2}e_m.
\]
The [receipt](optical_balance.json) gives weights with independent [quadrature checks](test_optical_balance.py). Account for source, η, radius, clock and derivative errors, finite beam size and departures from the static spherical model. A finite set of radii needs a validated interpolation or regularity bound for a band claim. A stationary result cannot establish the changing-source case by itself. See [other paths](four_paths.md) for a single release epoch and for the remaining OW-26 scope.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.optical_balance` in the repository root.
