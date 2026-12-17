# When does a measured exterior alphabet calibrate proper area?

**2a · Field measurements.** Compare signs written by the scalar field on a round rest cut. Thresholds are fractions of a measured reference response. Neither the cut area nor a number of spatial cells enters the gate settings. With three real angular channels and two thresholds, all eight simultaneous sign choices are distinguishable on the reference. At the same proper volume a narrower circumference leaves two distinguishable words. Freezing the smoothing width in the original coordinate clock restores eight.

**2b · Geometry.** For these probes, measured relative to one local proper width \(w\), the log number of words **per scheduled use** approaches \((\log2)A/(4\pi w^2)\). At any finite cutoff the code at smaller area embeds into the code at larger area, subject to the error margins below. This gives the one-sided test in [the fixed-volume comparison](RECONSTRUCTION.md#the-shortest-test-for-the-sign) on this record alphabet.

[Reader](rim_wave.py) · [Calculations](rim_wave.json) · [Independent projection and controls](test_rim_wave.py) · [Finite identities](RimWave.lean)

## Record and apparatus

Start with the two signed channels and calibrated complete-mode clocks of [the scalar reconstruction](plane_motion.md). Their half sum and signed difference give scalar translates. At equal marks the scalar overlap at combined proper width \(a\) is \(C_a=1/(a^2+d^2)\) in a local inertial comparison. Each signed mean uses the same reference on fresh matched copies. The teams use their own [lag pilots](plane_frame_source.json). If \(g\) is a delayed scalar mean divided by coincidence, \(1/g=(1+i\tau/w)^2\). The two clocks give \(w/\tau=1\) independently. Three common links give squared distances in those units of 1.625, 1.53125 and 1.40625.

Use a round rest cut on which the comparison has \(d^2=2R^2(1-t)\), \(t\) the angular cosine, \(R\) the independently measurable equatorial circumference divided by \(2\pi\). This chord formula needs a check in a different geometry. It holds exactly in the conformal family below. It is not a claim about geodesic distances through an arbitrary curved interior.

Apply a fixed width filter,
\[
 K(t)=\frac{4w^3}{\pi}\int_0^\infty
 [-\partial_{a^2}C_a]_{a=\sqrt{w^2+y^2}}\,dy
 =\left(1+\frac{2R^2}{w^2}(1-t)\right)^{-3/2}.
\]
The integrand in the original spectral comparison multiplies \(e^{-aE}\) by \(E/(2a)\), positive in the rest frame. Split the positive integrated multiplier by square roots between source and receiver. Finite differences of widths give another comparison of the kernel. The filter and the independent signed preparations are supplied apparatus. The [charged construction](wick_release.md) gives displacement control on smooth resolved windows. Approximation by such windows suffices on each finite list because the filtered kernel has finite norm. Nothing here establishes local access to those extended probes on the irregular screen.

## Which words are distinguishable?

Set \(x=R^2/w^2\) and \(0<\rho<1\) by \(\rho/(1-\rho)^2=x\). Apply \(1+2\rho\partial_\rho\) to \((1-2\rho t+\rho^2)^{-1/2}=\sum_j\rho^jP_j(t)\). The kernel becomes
\[
 \frac{(1-\rho)^3}{1-\rho^2}
 \sum_{j=0}^\infty(2j+1)\rho^jP_j(t).
\]
The spherical harmonic addition identity with measure \(d\omega/(4\pi)\) gives degree-\(j\) gain \(\rho^j\) relative to a monopole calibration. Difference across a fixed meridian keeps precisely the sine harmonics \(m=1,\ldots,j\). This mirror choice can be tested. Keeping all harmonics instead gives \((1+\rho)/(1-\rho)^2\) in the limit, with a different leading coefficient and an additional term.

For normalized angular functions \(f_i\), the source vectors are \(v_i=\int f_i(n)|n\rangle\,d\omega/(4\pi)\), with \(\langle n|n'\rangle=K(n\cdot n')\). Their Gram matrix is diagonal. A simultaneous signed source \(\sum b_i v_i,\ b_i=\pm1\), gives each calibrated test its own sign. Its squared norm is at most the trace \(K(1)=1\). Linear displacement or calibrated interference is essential. A normalized single-transition implementation needs a common known gain or an unused reference port. Each test can use an independent repeated preparation. Nonorthogonal unknown single-copy signals would not suffice.

Schedule \(M\) uses with fixed thresholds \((h-1/2)/M,\ 1\le h\le M\), independently of the area. On each use write only those signs whose reference gain exceeds threshold, with degree at most \(L\). Disabled channels are fixed blanks. This defines a bounded reporting protocol. To distinguish every pair of words, choose a slot where their signs differ. If its absolute response uncertainty is below threshold and the gain decision is resolved, the signs have disjoint intervals. Every combination is achievable by the signed sources. Thus a bank affords exactly
\[
 d=2^{\sum_{j=1}^L j n_j},\qquad
 n_j=\#\{h:(h-\tfrac12)/M<\rho^j\}.
\]
All scheduled uses count, with independently chosen payloads. The per-use logarithm divides by \(M\), without assuming an average over an unrecorded random gate. The number of copies required to estimate each sign is a separate resource. With bounded unit readings, independent repetitions and margin \(\delta\), a union bound for \(B\) means gives error at most \(2B\exp(-n\delta^2/2)\) after \(n\) repeats per mean. Calibration and quadrature cost must also fit the gain budget.

The threshold count increases monotonically with area at fixed proper width. Each ratio \(n_j/M\) differs from \(\rho^j\) by at most \(1/(2M)\). Allowing normalized gain error \(\epsilon\), the area inference obeys
\[
 \left|\frac{\log d}{M\log2}-\frac{A}{4\pi w^2}\right|
 \le \frac{L(L+1)}2\left(\frac1{2M}+\epsilon\right)
  +\frac{\rho^{L+1}(L+1-L\rho)}{(1-\rho)^2}.
\]
Use the measured dipole upper endpoint for the tail. The [finite proof](RimWave.lean) checks the polynomial reduction, monotonicity identity, finite tail and fixed-volume endpoint. Cutoff removal requires \(L^2/M\to0\), \(L^2\epsilon\to0\), and a vanishing tail. For a derivative one must take that limit first or beat the size of the area change in the errors. Finite gates can give a sign bound even on a plateau.

## Equal proper volume and the withheld comparisons

Use the regular aperture spanning L and R, with endpoints opposite on a coordinate sphere of radius \(r_0=13/8\). Continue the scalar as a conformally transported dimension-one field in the supplied metric
\[
 ds^2=\Omega^2(-dT^2+dr^2+r^2d\omega^2),\qquad
 \Omega^3=1+\beta(1-5r^2/(3r_0^2))>0 .
\]
Stationary rim clocks supply \(d\tau=\Omega(r_0)dT\). Two conformal factors in the scalar overlap cancel the change from coordinate to proper units, leaving the kernel above with \(R=\Omega(r_0)r_0\). Meanwhile the radial integrand \(4\pi r^2\Omega^3\) has integral \(4\pi r_0^3/3=17.97416422\) for every listed \(\beta\). Nested radial and angular rulers could test both quantities independently. This continuation is an assumption. Each comparison refers to a specified rest slice. A mere frame change must transport the angular cut and the proper-width four-vector together as in [the moving-frame test](plane_frame.md). New rest cuts and independent stress variations require fresh calibration.

The [flight scans](seam_ranges_source.json) determine ranges separately from the equal-mark responses. The generator aperture is known. The reader converts only relative angular gains into an area before opening the [two fitted flight intervals](seam_ranges.json). This is a consistency test on the same regular calibration. It is not a blind new survey.

| Rim clock factor | Proper width | Words at \(L=M=2\) | Bits in 65,536 uses, \(L=24\) | Inferred area | Survey area |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 8 | 173034 | 33.17885 | 33.18307 |
| .8 | 1 | 2 | 110757 | 21.23739 | 21.23717 |
| .8 | .8 | 8 | 173034 | 21.23447 | 21.23717 |

The second and third rows use \(\beta=.732\). At fixed coordinate width the count does not see the area change. A single binary threshold at \(1/2\) on the dipole distinguishes the first two rows because their gains are .545493 and .471693. The two-threshold test adds both independent quadrupoles. Direct angular integration of all eight sign sums on \(\sqrt3 y,\sqrt{15}xy,\sqrt{15}yz\) at three mirror pairs agrees with the eigenvalue forecast within \(3\,10^{-11}\). Reversing one receiving quadrupole fails all eight reference words. A second check integrates the energy and angular plane waves independently through degree five. At tolerance \(2\,10^{-8}\), the fine ladder has no unresolved gate. The propagated area error is below .030. The reference flight intervals include 3.25 and their corresponding areas lie within that allowance. These are calculated expectations and externally set tolerances. There is no physical sampling claim or Level 202 count.

## What belongs to the same register?

For this alphabet, all resolved signs at the reference survive every admitted increase in area at matched width. This gives \(b=0\) for the threshold \(A_*=A_0\) in Proposition N.190. Over a larger exterior it suffices to bound the reference excess of the full log count over this one by \(b\), and to prove conditional writability at the second cut. Independent controller histories, setup choices or additional retained measurements can enlarge that excess. A controller that simply duplicates the payload does not multiply the words. One must account for the actual joint register and compare all terms in common units per use. Nothing here proves the ceiling, its saturation, conditional access under changed interior preparations, or a universal gravitational coupling. The coefficient belongs to the stated filter, mirror and threshold protocol.

From the research repository run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.rim_wave
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_rim_wave.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/RimWave.lean")
```
