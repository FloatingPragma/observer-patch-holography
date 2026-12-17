# Calibrating depth without filter labels

**2a · What is measured?** L switches the sign of an earlier electric control. R compares its later mean, retaining every outcome. The input consists of the [six signed scans](seam_flight_source.json) with their setting names and ordering removed and a separate [transverse clock and planar comparison](seam_flight.md). An unknown positive gain can differ across scans. The approach recovers the square and fourth-power settings separately. Neither is required to have the same depths as the other.

**2b · What can be shared?** In the [five-setting experiment](seam_ranges.md), L and R can recover the planar coordinates of X and Y, the assignment of their square-filter magnitudes and the relative fourth-power sign before opening any S link. A point interpretation of the joint filters needs one more identification. The conclusion concerns regular scalar responses. There is no measured flight of an individual material holder into the volume.

[Inverse](reach_depth.py) · [Receipt](reach_depth.json) · [Independent checks](test_reach_depth.py) · [Lean](ReachDepth.lean)

## What is assumed

The two retained data sets are calculated expectations on the enrolled regular planar limit of Reciprocal Seam v4. The receipt hashes both inputs. Keep the [controlled pulse, common clock unit and complete scan](seam_flight.md). The per-sample allowances are \(2\,10^{-6}\) on the first scalar scans, \(10^{-8}\) on the independent transverse reading and \(10^{-7}\) on the second array. These include the earlier aperture, numerical and frequency-tail allowances. A physical shot budget has not been established.

Grant the six kinds of control, without identifying which record is which. Three profiles switch the odd contribution through negative, zero and positive. Three more measure the blank and each single square-filter magnitude separately with the other end blank. Write \(0<a<b\) for the square magnitudes, \(0<c<d\) independently for the fourth magnitudes and \(\lambda>0\) for their unknown relative product gain. Transfer these same filter pairs to the other comparisons. The S fixture in the first experiment and the S marker in the second have separately calibrated baselines.

## Separate the two Wick channels

Use the transverse signal to measure planar separation \(\rho\) and clock lead. For corrected time \(T\), let \(C_r\) be the twelve-box pulse shifted to \(r\) and divided by \(r\). Write \(r(x)=\sqrt{\rho^2+x^2}\), \(u_\pm=r(b\pm a)\), \(v_\pm=r(d\pm c)\). The cosine and sine products of the two surface channels give

\[
 \frac{C_{u_-}+C_{u_+}}2+s\lambda\frac{C_{v_-}-C_{v_+}}2,
 \qquad s=0,\pm1.
\]

All profiles can have their own gains. Since \(\sum T C_r\) is constant on the complete grid, normalize each profile by its own first moment. Only one of the sixty candidate midpoint relations survives all 25 sample intervals. The two extreme settings are ordered by their first corrected moments. If several triples fit, the reader refuses a unique answer.

For a polynomial \(p=T(T-z)^j\) with \(j=1,2,3\) and fixed numerical centre \(z\), weight a normalized scan by

\[
 p-\frac{h^2}2p''+\frac{31h^4}{240}p^{(4)},\quad h=1/8.
\]

The sampled pulse has first four central moments \(0,h^2,0,29h^4/10\), obtained by adding the moments of twelve independent centred boxes. The nonzero sampling harmonics of the twelfth sinc power vanish through fourth order, so the same moments hold at arbitrary fractional shifts. Expansion gives \(p(r)\) when the weight is averaged over a unit-mass pulse centred at \(r\). Thus a normalized single arrival returns \((r-z)^j\).

For midpoint readings \(E_j\) and the half difference \(O_j\) of the two extreme readings, ordered so \(O_1>0\), recover

\[
 u_\pm=z+E_1\pm\sqrt{E_2-E_1^2},\quad
 m=\frac{O_2}{2O_1},\quad \ell^2=\frac{O_3}{O_1}-3m^2,\quad
 v_\pm=z+m\pm\ell,\quad \lambda=\frac{O_1}{\ell}.
\]

Indeed \(O_j=\lambda((m+\ell)^j-(m-\ell)^j)/2\). Removing \(\rho^2\) from the squared arrivals gives the two squared sums and differences. This requires resolved nonzero separations. The remaining three one-way centroids refine the square magnitudes using differences of squares with a common clock lead.

| Magnitude or gain | Recovered interval, rounded out |
| --- | --- |
| Smaller square before refinement | .49809 to .50192 |
| Larger square before refinement | .87308 to .87691 |
| Smaller square after refinement | .499894 to .500106 |
| Larger square after refinement | .874934 to .875066 |
| Smaller fourth | .49173 to .50843 |
| Larger fourth | .86655 to .88326 |
| Relative gain | .99029 to 1.00998 |

The product \(\lambda cd=(z+m)O_1\) gives a sharper forecast than multiplying three loose intervals. At another baseline the two uncentred first corrected readings are \((u_-+u_+)/2\pm2\lambda cd/(v_-+v_+)\). Each of the reverse scans at R and both sets at the spare S admits a unique matching of all six profiles. The tests include an independent rational spline experiment with different square and fourth depths and odd gain .6, a relabelling of every profile, and a failed comparison with no odd response.

## Position before the third marker

In the second array, use reciprocal L links to R, X, Y to determine clock leads and ranges. Use R to X and R to Y in one direction only. Put L at the origin, R at \((D,0,0)\). At X or Y let \(u,v\) be the two ranges to the anchors. The plane coordinate along LR is \(x=(u^2+D^2-v^2)/(2D)\). For a proposed square magnitude \(a_i\), the other planar coordinate satisfies \(y^2=u^2-x^2-a_i^2\). Fix \(y_X>0\) as a convention.

A single XY scan selects one of eight possibilities for magnitude order, relative planar sign and odd polarity. Its first corrected reading lies in [6.6438339, 6.6438484]. Every alternative predicts at most 6.64147. Before opening S the plane locations are already within .00005 per component of X at (4.875, 2.81458) and Y at (1.625, −2.81458). The withheld odd reversal gives [6.5108024, 6.5108143] against [6.5106526, 6.5109643] predicted. The reverse XY comparison and both returns to R pass. After the link LS in both directions, RS and SX orient the spare marker. SR, XS, YS and SY also pass. These are overlapping calculations on existing records.

**Remaining ambiguity.** Interchanging the fourth settings alone leaves the sine product unchanged. Thus the equality of the pairs at each site is a testable further hypothesis. If gains transfer, duplicate X at both ends of a separated baseline. One quarter of the difference of the normalized \(p=T^3\) readings is \(\lambda c_X^2\), predicted in [.2394,.2611] or [.7436,.7880]. On separate regular-plane copies, the reader tests that extra comparison after the original inversion and repeats it for Y. Only the generator opens the original controller keys. The planar angular quadrature with the same two legs gives [.24809,.25191] for X and [.76366,.76759] for Y. The first experiment’s LS baseline at marks 21 through 43 leaves at least 5/32 between control windows even when Y is duplicated. The shorter LR fixture would have overlapping controls at the earliest comparison for Y. A separate rational spline evaluation checks all 92 new means within 0.00000006. This identifies which fourth magnitude each setting carries within the transferred family. It does not establish exact equality of paired continuous depths from finite precision. If each endpoint carries matching translated point filters, X has positive height by convention and Y negative, up to common reflection. Six times the absolute LRXY volume exceeds 3.428. This is conditional on the common Euclidean scalar interpretation.

## Exact controls have a cost

A finite signed control compact in both plane and time has an entire Fourier transform, bounded on real frequencies by its total variation. The normalized multipliers \(\cos(bq)\) and \(\sin(dq)/q\) are entire by their series in \(q^2=E^2-|p|^2\). Exact equality on an open real timelike band would continue to all frequencies. At \(E=0\) their values are \(\cosh(b|p|)\) and \(\sinh(d|p|)/|p|\), unbounded as \(|p|\) grows. The unit-mass time pulse does not change either value there.

The earlier spatial cutoff allows noncompact spatial controls. At fixed planar frequency 128, exact matching on a nonempty temporal frequency interval still forces the zero-frequency values for compact-time controls. For the larger recovered magnitudes the response requires total variation above \(2.16\,10^{48}\) and \(5.8\,10^{45}\) respectively per unit normalization. The reader uses a positive partial sum for the exponential. This bound assumes exact spectral matching at the specified mode. Approximate agreement at finitely many sampled readings has no such implied bound.

## Replay

From the research repository run

```sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.reach_depth
.venv/bin/python -B -m pytest -q --runxfail -W error -o consider_namespace_packages=true "$k/test_reach_depth.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/ReachDepth.lean")
```
