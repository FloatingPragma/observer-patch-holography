# Does changing the vacuum pull on a released tag?

**A straight boundary gives an inward inverse-square term. Restoring one missing contact also draws the probe inward in the finite tests, but with a different range dependence.** Neither reading gives a common acceleration for bodies of known mass. In particular, two preparations with identical initial locations, no currents and exactly the same exchange work for every momentum kick can accelerate in opposite directions.

The observers compare the location of one distinguishable stock before and after a short exchange exposure. They read the final stock wherever it arrives, without sorting by emitted field quanta. The mechanism is that two paths to the same observer leave slightly different electric records. How well the paths can interfere depends on the remote optical boundary. A single initial site has no second path at the order examined here.

[Design](DESIGN.md) · [Predictions](measurements.json) · [Finite replay](sphere.py) · [Planar integral](boundary.py) · [Scalar proofs](Release.lean) · [Independent checks](test_release.py) · [OW-26 and the source theorem](../NEWTON_GEM_AUDIT.md)

## What is measured and what is supplied

Use the [Reciprocal Seam chart, step and quantization](../../../SPEC.md#declared-construction). These are commissioned comparisons on complete archived spheres with new enrollment masks. The archives supply the owners and wiring. They contain no measurements of this release. Numbers below are instrument predictions.

* Put neutral weak upper singles at all owners. Replace one with a colour, a weak lower or a vacancy. The charge change \(q\) is respectively \(+1,-3,0\) in thirds. The first two have the same load as the host. On matched copies exchange the roles of upper and vacancy as the neutral host and neutral tag. This changes the diagonal load cost for the charged tags. The diagonal remains constant near release.
* A lower is balanced by three distant colours. One colour is balanced by two more colours and a lower. The parked compensator addresses are 895, 893, 892 on Level 3 and 3583, 3582, 3579 on Level 4. The neutral substitution requires none. For each possible tag location prepare the minimum squared electric field satisfying Gauss' law and the transverse c5 vacuum. Supply coherent equal amplitudes \(1/2\) for four adjacent positions with a common phase reference. Do not copy which alternative was prepared. This assumes coherent control over the dressings for different positions.
* Expose all available material exchanges in the probe region together, with the remote compensators parked. Use the [exchange and electric displacement](../../row_02/dressed_charge/ECHO.md) on every hop. Each contact contributes \((I-S_{ij})/2+8(L_i-L_j)^2\) for the dressed swap \(S\) and loads \(L\). Identical background stocks are quiet. At degree three the tag diagonal is \(3/2+24(\Delta L)^2\). There is no subsequent steering of the tag. The separate field advance is parked during this commissioned window. There is no static electrical potential in the release generator.
* On matched copies a designated observer at the second packet position compares a switch hand, an isolated exchange with unit gap. Its flip probability \(\sin^2(t/2)\) identifies the exposure on \(0\le t\le\pi\). All packets use the same exchange gain. A separate field pulse measures record depth under c3 and c6. The exposure has no demonstrated conversion to a proper clock tick.
* Each receiver reports the tag indicator to the launch observer. The ensemble means give the position histogram. Use regular face pitch one, row height \(d=\sqrt3/2\), and the mean depth of the three incident faces of an owner on the reference chart. The four positions have coordinates \(X=u+d(-2,-1,1,2)/3\). All three neighbours of each launch site average to its coordinate. The calibration applies to a patch of the screen. A three-dimensional proper ruler is open.

## Predicting a displacement from two paths

Write \(C\) for the oriented seam-by-face matrix and \(A\) for the diagonal matrix of areas. For the positive modes of \(A^{-1/2}C^\top C A^{-1/2}\) let
\[
 \Omega_j=\sqrt{\lambda_j(1-\lambda_j/36)},\qquad
 D_{ej}=\frac{(CA^{-1/2}U_j)_e}{\sqrt{\lambda_j\Omega_j}} .
\]
This is the [single crossing normalization](../../row_02/dressed_charge/ECHO.md) with c2 step \(1/3\) and c4 action \(\kappa=18\). The signed displacement on a path \(P\) is \(-qD(P)/\sqrt{2\kappa}\), where \(D(P)\) sums oriented edge rows. A common oscillator phase choice makes all electric displacements real and commuting. Histories arriving at the same owner have identical final longitudinal field. This follows from the Gauss update and uniqueness of the minimum-norm solution on a connected graph. Their difference is a circulation. The [independent test](test_release.py) solves both Gauss and face systems on all six charts.

The unobserved field multiplies the interference of two histories by
\[
 F(P-P')=\exp[-q^2\|D(P)-D(P')\|^2/(4\kappa)] .
\]
One can calibrate the norm on a separate copy by the zero-return probability for the combined displacement. [Delayed return counts](../../row_02/dressed_charge/ECHO.md) give a second calibration. Two individual one-edge probabilities do not determine a two-edge norm. Here the signed paths and c5 determine it. No occupation cutoff or final vacuum filter enters the tag histogram.

Write \(F_{ij}\) for one hop from position \(i\) to \(j\) against no hop, and \(F_{ijk}\) for two consecutive hops against no hop. The real preparation starts at zero velocity. In \(-\langle[H,[H,X]]\rangle\), each ordered two-hop path with distinct occupied endpoints contributes
\[
 -\frac{X_i+X_k-2X_j}{16} F_{ijk}.
\]
Returns cancel by the neighbour average. The constant diagonal cancels. There are just two paths up to reversal since the patch has no squares or triangles. A phase gradient \(e^{ikX}\) on matched launches measures the inverse recoil inertia \(B=\partial_k^2\langle H\rangle|_0\), also the velocity derivative at zero kick. Summing both orientations gives
\[
 -\ddot X=\frac{d}{24}(F_{012}-F_{123}),\qquad
 B=\frac{d^2}{36}(F_{01}+4F_{12}+F_{23}).
\]
The zero-current tag has \(B=1/8\) and no initial acceleration. Replacing the charged displacement by zero in the exchange leaves exactly this kinematic answer. This latter check is a change to the coupling, with no claim of charge conservation for that modified operation.

## Complete spheres

The [archive loader](../../row_29/forced_step/forced_step.py) checks the sphere hashes from release **20261203-electric-seams-v1**, seed 2026120113. The run manifest SHA-256 is **dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a**. The receipt also records the archive and mask hashes. Use the first triangular patch formed by three mutually adjacent pentagons on the coarse icosahedron. The face poles are 0, 15, 29 and 0, 45, 89 respectively. Starting at the first pole, put \(K=2^{\rm level}\). Compare three masks.

1. **Whole** enrolls every contact.
2. **Point** omits one seam between faces immediately across the central column at depth \(K\).
3. **Row** omits the seams along a spanning path on the circle of faces at depth \(K\). This merges the row into one c2 face without disconnecting the owners. There are 39 removed contacts on Level 3 and 79 on Level 4.

For every allowed launch depth \(3\le n\le K-2\) the sending face emits a circulation on a separate reference copy. The receiver at the basal row records the first nonzero magnetic change after \(K-n\) field records under each mask. These are mean signals. They do not imply detection at single-copy sensitivity. The released coordinates increase **toward** that row on the spheres. Thus the reported single-chart value named inward points to the pole, and the matched contrast toward the row is the whole value minus the changed value. The untouched pentagon alone gives both signs on Level 4.

At all 16 placements and for both charged probes, merging the row gives a positive acceleration contrast toward it. Removing just one seam gives a negative contrast in all 16. Reversing the latter intervention by restoring the seam gives a positive contrast. On Level 4 the [independent c5 energy account](../free_attraction/cuts/VACUUM.md), \(H_{\rm vac}=\sum_j\Omega_j/2\), changes by approximately **−81.258** on merging the row and **+1.14376** on restoring the contact. These are radiative energies in action units. They omit source actuation, material work and longitudinal energy. Their signs already distinguish the mechanisms.

| Level 4 records to row | Restoring contact, \(q=-3\) | Merging row, \(q=-3\) |
|---:|---:|---:|
| 3 | \(4.257\,10^{-6}\) | \(8.121\,10^{-6}\) |
| 5 | \(4.260\,10^{-7}\) | \(3.700\,10^{-6}\) |
| 7 | \(8.296\,10^{-8}\) | \(2.379\,10^{-6}\) |

Units are pitch per squared exposure. This table compares the same staggered column. The other parity has a different offset from the single contact and a much smaller effect. The full receipt includes both. An inverse-square fit to the compact contrast is unsupported even within the displayed parity.

### Direct count prediction at nonzero exposure

In a separate computation sum all paths through seven hops for \(t=1/32\) on Level 4. For each final owner and net signed electric path, sum the amplitudes \((it/2)^m/(2m!)\) over lengths \(m\). All diagonal terms are identical through this depth. Form the probability at that owner with the full pairwise interference factor above. This gives 1,528 distinct final owner and electric history pairs per launch. The receipt lists probabilities in bins \(3(X-u)/d\). The first launch uses owners 200, 248, 251, 250 and the second uses 254, 255, 252, 246.

| Packet start | Charge | Point shift | Whole shift | Row shift |
|---:|---:|---:|---:|---:|
| 200 | −3 | \(1.5274\,10^{-10}\) | \(1.9324\,10^{-10}\) | \(1.3546\,10^{-9}\) |
| 254 | −3 | \(5.1480\,10^{-11}\) | \(2.5944\,10^{-10}\) | \(2.0656\,10^{-9}\) |
| 200 | +1 | \(1.8016\,10^{-11}\) | \(2.2794\,10^{-11}\) | \(1.5949\,10^{-10}\) |
| 254 | +1 | \(6.0723\,10^{-12}\) | \(3.0604\,10^{-11}\) | \(2.4306\,10^{-10}\) |

In the interaction picture the hopping norm is at most \(3/2\) by degree and unitarity. Iterated Duhamel expansion with the exact remaining propagator bounds the omitted vector norm by \(\epsilon=(3t/2)^8/8!\). The sum of absolute probability errors is at most \((2+\epsilon)\epsilon\) by Cauchy–Schwarz. The whole sphere's depth from the pole is at most \(3K\), giving a centroid truncation bound \(3Kd(2+\epsilon)\epsilon\le4.81\,10^{-14}\). This bound excludes floating error and statistical uncertainty. A single uncertainty of order one pitch would require order \(10^{20}\) independent copies to resolve a \(10^{-10}\) shift in the mean. No such observation is claimed.

## Why the straight boundary gives an inverse square

The analytic continuation uses an infinite regular screen with a complete horizontal row of faces merged. First let the horizontal period tend to infinity at fixed strip width and fixed measurement points. Nonuniform horizontal modes vanish on the merged row. A uniform mode on the strip has weight inverse in period and drops out. Then extend the strip away from the row. This gives the half-plane with odd reflection across its boundary. The result applies to this continuation. Extrapolating the finite belt or a compact source to this limit would require a separate argument.

Here positive \(X\) points **away** from the merged row. Let \(r\) count rows, \(R=dr\), and \(u,v\) be horizontal and row Fourier coordinates. The signed three hops have symbols
\[
 a=1-e^{i(u/2-v)},\qquad b=1-e^{iu},\qquad
 c=e^{i(u/2+v)}-e^{iu}.
\]
For \(p=a+b,\ s=b+c\) and each individual hop \(f\) use the same integral, with normalized measure \(du\,dv/(2\pi)^2\) on \([-\pi,\pi]^2\),
\[
 \lambda=6-2\cos u-4\cos(u/2)\cos v,\quad
 W=\lambda^{-3/2}(1-\lambda/36)^{-1/2},
\]
\[
 K_f=\bar K_f-I_f,\quad \bar K_f=\int W|f|^2,\quad
 I_f=\int W\operatorname{Re}\!\left[e^{2irv}f(u,v)\overline{f(u,-v)}\right].
\]
The subtraction follows by extending the boundary modes oddly. A [finite strip check](test_release.py) compares the reflected periodic sum to direct diagonalization. Reflection and translation give \(\bar K_p=\bar K_s\), numerically 0.543868239. Each image vanishes at large distance since its integrand apart from the translation is integrable.

In Cartesian momentum \(k=(u,v/d)\) the singular part of \(W\) is \((3/2)^{-3/2}|k|^{-3}\). Its inverse transform with the cell Jacobian \(d\) is \(-g|x|\), up to constants killed by the differences, where \(g=d/[2\pi(3/2)^{3/2}]\). Indeed a Laplacian reduces the transform to that of \(-1/|k|\), and \(\Delta |x|=1/|x|\) in two dimensions. The difference of the two image numerators vanishes to third order since the first moments of \(p,s\) agree. Subtracting the leading kernel near zero leaves a remainder of order \(|k|^2\) with integrable second derivatives. Two integrations by parts give \(o(R^{-2})\) by Fourier decay. The same estimate applies to the smooth exterior of the cutoff, treating each shift of the continuum kernel separately.

The weights for \(p\) are \((2,-1,-1)\) at \((0,0),(1/2,-d),(1,0)\). For \(s\) they are \((1,1,-2)\) at \((0,0),(1/2,d),(1,0)\). Expand each image separation as
\[
 2R+y_i+y_j+\frac{(x_i-x_j)^2}{4R}
 -\frac{(x_i-x_j)^2(y_i+y_j)}{8R^2}+O(R^{-3}).
\]
The first two terms cancel by zero sum. The square term agrees for the two paths. The weighted cubic sums are \(d/2\) and \(-d/2\), respectively. Hence \(I_p-I_s=gd/(8R^2)+o(R^{-2})\). Substitution in the exact acceleration gives the unfitted limit for this boundary and this preparation,
\[
 \lim_{R\to\infty}R^2(-\ddot X)
 =\frac{d^2 q^2 g}{768\kappa}\exp[-q^2\bar K_p/(4\kappa)] .
\]

| Tag | \(R^2(-\ddot X)\) at 64 rows | Limit | Mobility there |
|---|---:|---:|---:|
| Colour | \(4.04087\,10^{-6}\) | \(4.03981\,10^{-6}\) | 0.124687 |
| Lower weak | \(3.42410\,10^{-5}\) | \(3.42262\,10^{-5}\) | 0.122207 |
| Neutral | 0 | 0 | 0.125000 |

The [quadrature](boundary.py) compares 576 and 768 nodes per axis after a cubic change of variables. All path costs agree to \(10^{-10}\). This is a numerical convergence check. The leading power follows from the kernel argument above.

## Which neutral probes share this reading?

For a sparse neutral collection of **single substitutions** into the upper background, use separate aligned packets at the same depth with supports separated by more than four hops. Include all charge positions coherently with their joint longitudinal dressing. At the order of the initial acceleration, different tags use disjoint material contacts and their common electric displacements commute. The cross double commutators vanish. The first two moments of motion are additive, with no assertion of long-time binding. Neutrality forces three colours per lower. With inverse mobilities \(m_i=1/B_i\) calibrating the impulses for a common small velocity, the acceleration of the inertial centroid is
\[
 a_{\rm neutral}=\frac{3m_+a_+ + m_-a_-}{3m_++m_-}.
\]
Every nonempty such collection gives the same initial acceleration. At 64 rows this is \(3.81029\,10^{-9}\). Adding one mobile vacancy to a four-tag group dilutes it to \(3.05284\,10^{-9}\). Ordinary mass universality does not follow from the restricted agreement.

There is a stronger control at fixed loads, charge, positions and recoil curve. Let \(s_1,s_2,s_3\) be bond signs and use amplitudes \((1,s_1,s_1s_2,s_1s_2s_3)/2\). In ensemble A take all signs positive with probability \(2/3\) and all negative otherwise. In ensemble B choose one negative sign uniformly. Both have zero current on every bond in each preparation and mean sign \(1/3\) on each bond. Their expected work agrees for every applied phase profile. Their positive mobilities are both \(B/3\). The adjacent sign products have means \(1\) and \(-1/3\). Their initial accelerations are therefore \(a\) and \(-a/3\). The [Lean identities](Release.lean) check the scalar reduction, signs, recoil positivity and neutral collection claims. The analytic kernel and operator reduction are informal. The [path test](test_release.py) independently sums all ordered two-hop paths, including returns, on the Level 3 graph.

**Decision for OW-26.** A remote change of reconstructed optical area can affect released material positions. The squared inverse distance is derived for an extended boundary in two dimensions. A measured mass of a compact body, common acceleration independent of probe preparation, a proper-time and range comparison and the ordinary gravitational strength remain open. In the [G1–G6 chain](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) these records do not establish a conserved, normalized active stress and the small-ball response of the same source. The local result excludes treating this vacuum contrast alone as that implication.

## Replay

From the RER root, with the registered archives mounted and dependencies available, run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
D=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.measure --verify
python -B -m pytest -p no:cacheprovider -W error -q "$D"
(cd Lean && lake env lean -DwarningAsError=true "../$D/Release.lean")
~~~

The replay compares the recomputed, rounded nine-significant-digit record with the committed JSON. Omit the verification flag to print the measurement bank.
