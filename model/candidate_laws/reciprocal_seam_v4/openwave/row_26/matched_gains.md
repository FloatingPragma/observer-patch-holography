# Can one frame per detector reconcile the responses?

**2a · Observer comparison.** The nine holders count terminal marker positions at cut 12 after the [same fourteen launches](source_metric.json). Consider two readers. One uses position alone. The other measures [the extra information supplied by the GH arm label](source_bounds.md), dividing by the squared half-separation of the two arms before taking the small-separation limit. Each reader resolves three independent launch directions at the centre \(s=1/3\). Both use the same calibrated source variable.

Every metric can be aligned at this one reference point by an invertible linear transformation. **No pair of the eight responses can also agree to first order under those fixed transformations.** This holds even if each detector has its own drifting isotropic length unit and its own smooth dial calibration with nonzero local slope. The test needs only first spatial derivatives of terminal probabilities.

| Reader | Marker | GH flux | Trace of the fractional metric change | Smaller gap / total span |
|---|---|---|---:|---:|
| Label | 4 | 0 | (−1.236, −1.234) | (.1368, .1376) |
| Label | 4 | 6 | (−1.752, −1.750) | (.2459, .2468) |
| Label | 5 | 0 | (−.0006, .0006) | (.2938, .2947) |
| Label | 5 | 3 | (−.288, −.286) | (.2470, .2478) |
| Position | 4 | 0 | (.1051, .1053) | (.2685, .2692) |
| Position | 4 | 6 | (.1277, .1278) | (.2159, .2166) |
| Position | 5 | 0 | (.1598, .1600) | (.1684, .1691) |
| Position | 5 | 3 | (.1646, .1648) | (.1968, .1975) |

The bounds allow simultaneous absolute errors of \(2\times10^{-10}\) per raw probability and \(10^{-8}\) per squared launch norm. They are tolerances around the supplied model predictions. Actual finite samples have no established precision here. The small trace for marker 5 with zero GH flux has unresolved sign.

## A comparison that removes the choice of units

For each outcome write \(p\) for its probability and use a dot for the calibrated derivative in \(s\). Write \(u=\dot p/p\), \(b=d\log p\), \(a=du\), where \(d\) varies the three launch coordinates. The [probability inversion](spot_bounds.md) gives \(p,dp,\dot p,d\dot p\). Affinity in \(s\) gives \(\dot a=-2ua\) and \(\dot b=a\). Thus

\[
\begin{aligned}
 g_\text{label}&=\sum p aa^T, &
 \dot g_\text{label}&=-3\sum p u aa^T,\\
 g_\text{position}&=\sum p bb^T, &
 \dot g_\text{position}&=\sum p (u bb^T+ab^T+ba^T).
\end{aligned}
\]

A fixed congruence \(g\mapsto J^TgJ\) changes \(W=g^{-1}\dot g\) by similarity. The trace, twice the log volume slope, already separates all eight cases on the stated dial and fixed units. Now allow \(g(s)\mapsto c(s)J^Tg(f(s))J\) with \(c>0\) and \(f\) mapping the reference to itself. All eigenvalues undergo the same affine change \(\lambda\mapsto c'/c+f'\lambda\) at the reference. For three distinct ordered eigenvalues, the smaller consecutive gap divided by the full span survives even a reversal. The eight enclosures in the last column are disjoint.

The [calculation](matched_gains.py) uses a numerical frame to suggest axes and three brackets. Arb verifies nonsingularity, metric positivity by the Gram form and positive determinant, then opposite signs of \(\det(\dot g-\lambda g)\) at the ends of each disjoint bracket. The cubic has exactly these three roots. The [control](test_matched_gains.py) independently changes frame, reverses the source dial and drifts the unit, preserving the gap ratio.

**2b · Limit.** This excludes a common metric obtained by recalibrating these local responses as stated. A source-dependent anisotropic instrument or a change of the base event can alter the comparison. With a freely varying matrix \(J(s)\), even \(J(s)^Tg(s)J(s)=I\) is possible. A physical ruler needs independent constraints on that freedom. No proper length, gravitational coupling or spacetime curvature follows from these directional rates alone.

[Enclosures](matched_gains.json) · [Source data](source_metric.json) · [Measured inputs and assumptions](spot_bounds.md)
