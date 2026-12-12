# Does a matter clock predict the acceleration near face 0?

**Twelve local material hands predict the initial acceleration exactly in the measured model.** They do so through the contrast of the oscillation. The period of every isolated switch stays fixed. A second calculation using only directional readings at neighbouring faces predicts the sign, with a 0.43% discrepancy for the weak lower at face 21 and 19.45% at face 4.

The packet's phase rate, how fast it loses coherence with a parked copy and its recoil give different candidate redshifts. Two preparations with identical phase and recoil gradients even accelerate in opposite directions. The measured effects resolve a charge-dependent response of an extended packet. A common proper clock shift and attraction between weighed bodies remain open.

[Binary records](stations.json) · [Predictions](readings.json) · [Acquisition](reader.py) · [Inference](gradient.py) · [Checks](test_gradient.py) · [Lean identities](Gradient.lean) · [Separate optical comparison](../source_law/README.md)

## The observers and the standard of comparison

Take the [six-site launch](../cone/README.md) on the fully enrolled Level 4 chart, release 20261203-electric-seams-v1, seed 2026120113, run manifest SHA-256 **dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a**. On the bisector from pentagonal face 0, receivers 14, 57, 53 and 228 collect comparisons at faces 4, 9, 43 and 21. Their surveyed centre distances are respectively one, two, three and four times \(\sqrt3\) face spacings. Each comparison uses replicas. The loaded archive supplies wiring. The material and field preparations, comparisons and binary mean readouts are commissioned simulations.

The tag replaces a neutral upper single. It is a lower weak single with charge \(-3\) in third units, a colour with \(+1\), or a vacancy with zero. Keep owners 3583, 3582 and 3579 parked with the [balancing charges](../README.md), minimum longitudinal Gauss dressing and c5 radiative vacuum. The phase references join the alternatives coherently. The field step is parked during the material exchange window.

At each station a separate isolated exchange times the exposure. Together with the [marked light calibration](../../../row_27/pentagon_light/README.md) we use one exposure per c3 field comparison on reference copies. Thus the long-wave speed squared from the [c2 dispersion](../../../../SPEC.md#electric-seams) is \(c^2=(\sqrt{3/2}/3)^2=1/6\). The shared exposure convention is supplied. The receivers can compare the ratios of locally recorded phases over equal hand intervals without synchronizing clock origins. The experiment supplies no proof of a proper-time conversion.

The [static release and clock theorem](../../mass_gravity/release/README.md) gives \(v^2/c^2=1-(N_i/N_o)^2\) for a free body falling from rest at \(o\) to \(i\). For an infinitesimal inward proper drop \(\delta R\), \(v^2=2a_{\rm in}\delta R+o(\delta R)\). A candidate common rate \(\nu\propto N\) must therefore give
\[
 a_{\rm in}=c^2\partial_R\log\nu .
\]
If its acceleration is \(C/R^2\), this implies
\[
 C_\nu=\frac{c^2\log(\nu_o/\nu_i)}{1/R_i-1/R_o}=C.
\]
This is the weak-field consistency check using the stated local ruler and hand calibration. The proof assumes that the comparison measures a common static lapse. It cannot establish that premise by definition.

## A finite prediction from twelve isolated switches

For a seam \(a,b\) let \(|a\rangle,|b\rangle\) denote the two dressed alternatives. For the isolated dressed exchange \(S\), put \(F=\langle b|S|a\rangle\). In the common c5 phase convention \(F=\exp(-q^2 K/72)>0\) for the [single transfer cost](../../../row_02/dressed_charge/ECHO.md). Each sender prepares \((|a\rangle\pm i|b\rangle)/\sqrt2\). Receiver \(b\) reads arrival after exposure \(t\). Because \(S^2=I\), the exact probability with all field exits retained is
\[
 P_b^\pm(t)=\tfrac12(1\pm F\sin t).
\]
At \(\pi/2\) subtract the two means. All 48 contacts over four launches and all three tags also pass the held exposure-one and half-turn checks. The switch gap is one. The changing slope at zero comes from visibility. Equivalently, preparing the two real sign choices gives a **difference of initial mean phase rates** \(F\) in the same exposure units. Those real preparations need not be eigenvectors.

On a central hexagon \(f\), take the six rim seams and one outward seam at each corner. Write \(F_j\) for the rim seam from owner \(j-1\) to \(j\), and \(O_j\) for the outward seam from \(j\). The two inward-facing mode rows \(x,y\) for a path through corner \(j\) sum for the two-hop displacement, while the outer seam has row \(\pm(x-y)\) by the closed dual triangle. Thus
\[
 \|x+y\|^2=2\|x\|^2+2\|y\|^2-\|x-y\|^2,\qquad
 L_j=\frac{F_j^2 F_{j+1}^2}{O_j}.
\]
For the real equal-amplitude packet the [double-commutator result](../cone/README.md#first-response-from-the-shared-electric-records) now gives \(\ddot X=\sum_j v_j L_j/12\), where \(v_j\) is the measured corner position relative to the centre. No moving-packet record or measurement of a two-step path enters this forecast.

| Face | From twelve hands, lower | Held lower | From twelve hands, colour | Held colour |
|---|---:|---:|---:|---:|
| 4 | 55.611706 | 55.611703 | 6.554684 | 6.554697 |
| 9 | 12.711334 | 12.711331 | 1.499084 | 1.499057 |
| 43 | 4.677773 | 4.677752 | 0.551723 | 0.551729 |
| 21 | 1.719814 | 1.719797 | 0.202863 | 0.202848 |

Units are millionths of a face spacing per squared exchange exposure. All vacancies give zero. Ignoring the outward readings by setting \(O_j=1\) overstates the charged acceleration by at least 35%. The [replay](measure.py) opens the held release only after the predictions. It checks the station and archive identities and saves the SHA-256 of the reference.

The counter divides a binary **mean** into \(10^{10}\) parts. Each difference has error at most \(10^{-10}\). Substituting lower rim and upper outward bounds, then the opposite bounds, brackets each \(L_j\). Summing the absolute projection errors gives at most \(9.63\times10^{-11}\) in unscaled acceleration. The held nine-digit receipt adds up to \(5\times10^{-13}\). This bounds rounding under the ideal simulator, excluding floating arithmetic, preparation error and finite-shot fluctuations. Resolving a mean near \(10^{-10}\) precision by sampling can require order \(10^{20}\) copies.

## Which scalar readings behave like gravity?

Write \(m=\overline F\) on the six sides and \(l=\overline L\). The [exchange generator](../README.md#what-is-measured-and-what-is-supplied) has tag diagonal \(D_0=3/2+24(\Delta{\rm load})^2\). A comparison with a parked copy has amplitude \(\langle e^{-itH}\rangle\). Its initial phase slope in magnitude and its initial loss of visibility give
\[
 E=D_0-m,\qquad \sigma^2=-\partial_t^2\log|\langle e^{-itH}\rangle|_{t=0}
 =3/4+l/2-m^2.
\]
The three returns at each site contribute \(3/4\) and the two through-corner orientations give \(l/2\). Alternating the launch signs around the ring reverses the mean hopping term and gives phase difference \(2m\). The probability of leaving the ring starts as \(t^2/4\) because each outer exit has one parent, giving escape amplitude rate \(1/2\). The replay infers all four quantities from the switches. These are initial phase, visibility and escape scales. A late-time periodic line would require a further measurement.

Let \(B_r=\sum_j F_j (b_j\cdot n_\perp)^2/18\) be the inverse radial inertia from a phase kick, with \(b_j\) the normal to side \(j\). Test \(1/B_r\) as a candidate rest-energy clock by holding the speed fixed. Separately test \(a=B_r\partial_R E\) as a slow Hamiltonian energy gradient, independent of an additive phase reference. A common mass shell has to justify either identification. In particular, for a constant proper mass on a static metric the Hamiltonian in common time is \(N\sqrt{m_0^2c^4+c^2p^2}\). With proper momentum its curvature is \(N/m_0\), so the inverse-curvature clock is a different hypothesis, a varying inferred local rest mass.

| Lower, inner to outer | Packet release \(R^2a\) at endpoints | Phase \(E\) | Spread \(\sigma\) | Phase difference | Inverse radial recoil | Work times mobility |
|---|---:|---:|---:|---:|---:|---:|
| 4 to 9 | 166.84, 152.54 | 250.59 | 137.10 | −133.74 | 145.15 | 127.93 |
| 9 to 43 | 152.54, 126.30 | 214.56 | 113.61 | −114.56 | 144.17 | 109.55 |
| 43 to 21 | 126.30, 82.55 | 159.96 | 84.11 | −85.42 | 132.20 | 81.67 |

All columns show coefficients multiplied by \(10^6\). For work the interval uses the mean of the two endpoint mobilities. Exact inverse-square scaling fails on this finite sphere. The pair estimates are diagnostics of that hypothesis, with no interpolation of the measured force assumed. The isolated switch frequency and escape rate each predict zero.

### Conditional smooth limit with all scales fixed

Use precisely the [smooth cone hypothesis](../cone/README.md#analytic-long-wave-prediction). Put \(p=6/5\), \(g=d/[2\pi(3/2)^{3/2}]\), \(d=\sqrt3/2\), \(\alpha=q^2/72\), \(h=\alpha g/4\) and \(t=\exp(-\alpha K_1)\) for the flat single-hop cost. The independent flat integral gives \(K_2=3K_1\). Define
\[
 (A,D)=\int_0^\infty
 \frac{-p\sin(p\pi)\,(1,\cosh u)}
 {\pi[\cosh(pu)-\cos(p\pi)]\cosh(u/2)}\,du
 =(0.167089585,\ 0.368808800).
\]
In the rotated-image calculation, one mixed derivative of \(-g|x-O_\theta y|\) in each argument is \(g(I-ww^\top)O_\theta/|x-O_\theta y|\), with \(w\) the normalized separation. At coincident points the radial and transverse diagonal entries have numerators \((1+\cos\theta)/2\) and \(-(1-\cos\theta)/2\). The symmetric images \(\theta=\pi\pm iu\) therefore give the smooth correction tensor
\[
 M=\partial_x\partial_y H|_{y=x}
   =-\frac{g}{4R}\operatorname{diag}(D-A,D+A)
\]
in radial and transverse order. Here \(H\) denotes the smooth covariance correction of the cone.

The ring averages are \(m=t(1+hD/R)\) and \(l=t^3(1+3hD/R)\) through first order, using the squared first moments 1 and 3. The two mobilities are
\(B_{r,\perp}=t[1+h(D\pm A/2)/R]/6\)
by the six directions' fourth moments. Substitution in the clock test gives the following ratios to the [release coefficient](../cone/README.md) \(C_a=h t^3(9A+6D)/48\).

| Candidate predictor | Colour | Lower |
|---|---:|---:|
| Packet phase \(E\) | 1.588 | 1.590 |
| Visibility scale \(\sigma\) | 0.798 | 0.829 |
| Difference of initial phase rates | −0.800 | −0.850 |
| Inverse radial recoil | 0.981 | 1.042 |
| Inverse transverse recoil | 0.619 | 0.657 |
| Work gradient times radial mobility | 0.796 | 0.812 |

The closest reading, inverse radial recoil, changes when the impulse direction changes. Also \(E_\infty B_\infty\) equals 0.08354 for a colour, 0.08512 for a lower and 4.08333 for a vacancy. The chosen phase reference and recoil do not yield a shared rest-shell speed.

**A control independent of an overall time conversion.** Use real bond signs around the packet. In one ensemble take every sign positive with probability \(2/3\) and every sign negative otherwise. In the other take two nonadjacent negative bonds uniformly among nine choices. Products around the loop are one. Each edge has mean sign \(s=1/3\). Adjacent products have means \(b=1,-1/3\) respectively. Both rates \(D_0-sm\) and both recoil curves coincide at every station. The accelerations are \(a\) and \(-a/3\). The unresolved echo has spread squared \(3/4+b l/2-s^2m^2\), and its smooth clock gradient even has the wrong sign for each ensemble. This rules out attributing the difference to the tested phase zero, an overall speed conversion or the tested recoil calibration. The control does not identify which preparation a free composite body would select.

## An independent prediction using directional measurements

A directional comparison retains more information than a common scalar rate. The measured quantity is \(V_{ij}=\operatorname{Re}\langle \dot X_i\psi,\dot X_j\psi\rangle\) for \(\dot X=i[H,X]\) at release. Here \(V\) denotes velocity second moments, distinct from the [optical scalar](../source_law/README.md).

### Finite binary instrument

On each surrounding hexagon split a coherent control uniformly among three matchings. Two take alternating sides of the ring and one takes all six outer seams. Every launch owner has one outgoing bond in each matching. For a selected unit direction \(u\) set a flag amplitude \(\sqrt3\,u\cdot(x_a-x_b)\) on the hop from \(a\) to \(b\), then execute the matching's full swaps. Its absolute value is at most one by the surveyed bond length. Keep both signs coherently and recombine the control onto its uniform output. This controlled apparatus is supplied. All final owners contribute to one binary outcome, joint flag and uniform port versus all other readings.

Each oriented hop has amplitude \(\sqrt3\,u\cdot(x_a-x_b)/3\) relative to the input site, including the same electric write. The velocity operator gives the same amplitude up to phase and a factor \(2/\sqrt3\) between the two instruments. The success probability is consequently \(4u^\top V u/3\). The two Cartesian axes and their normalized sum determine all three entries. The [acquisition](reader.py) sums the arrivals and their overlaps, with no acceleration data.

### Prediction at a different station

The exact ring result and leading smooth variation are
\[
 V=\frac I8+\frac1{12}\sum_j(v_j v_j^\top-I/4)L_j,\qquad
 \delta V=\frac{\alpha t^3}8[(\operatorname{tr} M)I-M]+O(R^{-2}).
\]
The first formula follows by summing the ordered pairs of hops to the same endpoint. The second uses \(L_j=t^3(1-3\alpha e_j^\top M e_j)+O(R^{-2})\) with \(e_j=\sqrt3 v_j\) and the six second and fourth moments. Let \(T_{abc}=\partial_{x_a}\partial_{y_b}\partial_{y_c}H\) on the diagonal. The [release expansion](../cone/README.md#the-six-directions-select-a-radial-derivative) has component
\[
 (-\ddot X)_a=\frac{\alpha t^3}{12}\left(\frac94 T_{abb}+\frac32 T_{bab}\right)+O(R^{-3})
\]
with repeated \(b\) summed. Differentiating \(M\) on the diagonal gives \(\partial_a\operatorname{tr}M=2T_{bab}\) and \((\operatorname{div}M)_a=T_{abb}+T_{bab}\). Eliminate \(M\) to obtain
\[
 \boxed{-\ddot X=\tfrac54\nabla\operatorname{tr}V-\tfrac32\operatorname{div} V+O(R^{-3}).}
\]
For a radial \(1/R\) correction this reduces to \(a_{\rm in}=(5\partial_R V_{rr}-\partial_R V_{\perp\perp})/4+O(R^{-3})\). The sign mixtures multiply the varying part of \(V\) and the predicted acceleration by the same \(b\).

Evaluate the spatial derivatives on the finite graph with \(\partial_i V\approx\sum_j b_{ji}V(x+b_j)/3\), exact on affine data by the regular directions. **Only the six neighbouring faces enter this estimate.** No pulse or motion at the centre is needed. The centre's own three flags are kept as a separate check against its switch prediction.

| Centre | Neighbour prediction, lower | Held lower | Relative difference |
|---|---:|---:|---:|
| 4 | 66.43077 | 55.61170 | +19.45% |
| 9 | 13.16846 | 12.71133 | +3.60% |
| 43 | 4.73892 | 4.67775 | +1.31% |
| 21 | 1.72717 | 1.71980 | +0.43% |

The acceleration units are again millionths. Against the held colour readings the differences are 19.44%, 3.60%, 1.29% and 0.45%. The vacancy gives zero. Rounding a flag probability contributes at most \(3/(8\times10^{10})\) to a diagonal entry and twice that to the mixed entry. Since \(\sum|b_{ji}|/3\le 4/3\), the total error from counters is at most \(3\times10^{-10}\) in acceleration. The discrepancies exceed it. Finite spacing, other curvature on the sphere and the unresolved discrete-to-continuum transfer are outside that bound.

The result gives a conditional common formula for the charge and sign dependence through measured velocity fluctuations. The exact twelve-switch result does not require the smooth limit. Neither establishes a scalar lapse or converts the optical pentagon's [energy](../energy/README.md) into the mass of an attracting body.

## Replay

From RER with the archive mounted, run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
D=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/clock_gradient
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.clock_gradient.measure --verify --acquire
python -B -m pytest -p no:cacheprovider -W error -q "$D"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$D/Gradient.lean")
~~~

Omit the acquisition flag to replay the inference using the stored means. The [Lean file](Gradient.lean) checks the finite scalar identities for the switch, the flag, the sign control, the derivative contraction and the split between impulse directions. The operator and analytic arguments are given above.
