# A moving reflector fits all seven returns just below the limit

**Scope of this example.** These trajectories use the original 0.008273 raw radian allowance. The [direct test of the same counts](angular/README.md) excludes 0.008538 at simultaneous 99% coverage on the Level 202 double-pulse panel.

Each panel admits a genuinely oblique free trajectory **one grid step below** its [exclusion threshold](README.md#seven-actual-tags-on-the-registered-apertures). On the Level 202 double-pulse hand, for example, 0.008538 per reference radian works. No rate of 0.008539 or higher works in the same timing model. Zero also works. These two close numbers locate the **upper edge of compatibility**. They do not locate the physical rate.

| Home panel | Feasible oblique rate | Excluded from | Fourth offset at feasible rate | Fourth offset one step higher |
|---|---:|---:|---:|---:|
| Level 13, one pulse | 0.011371 | 0.011372 | −0.999761 | −1.000103 |
| Level 13, two pulses | 0.007980 | 0.007981 | −0.999756 | −1.000244 |
| Level 202, one pulse | 0.011145 | 0.011146 | −0.999948 | −1.000285 |
| Level 202, two pulses | 0.008538 | 0.008539 | −0.999925 | −1.000446 |

The offsets are changes in the fourth half-time divided by its allowance. Absolute values above one fail for this fixed midpoint. Each panel has its own trajectory. This is a retrospective construction chosen after the exclusion test. It asks which observations are possible within the widened timestamp intervals, with no further relation imposed among the clock errors. It assumes prompt light, two freely moving observers, calibrated proper time up to a common conversion and constant positive curvature, as in the [main proof](README.md).

## Constructing a single path through the readings

[Calculation](witness.py) · [Four paths and all offsets](witnesses.json) · [Source counts](../comoving_echo/results.json) · [Receiver and beacon identities](receipt.json)

Compute home angles from the quadrature counts C, S and number of trials M using the argument of (6C−M) + i(6S−M). Lift each angle assuming the true advances stay in (0, π) with no missed windings. Divide by pulse duty. Use these central values for all seven midpoints m and measured half-times x. The numerical check encloses these angles independently with 45-digit interval arithmetic and compares the reconstructed launches and returns with the original floating-centred boxes of half-width δ = 0.008273 / duty. The source belongs to release `20261203-electric-seams-v1`, with the manifest hashes and clock-receipt digest checked against the main comparison.

Let u and w be the first and last midpoints. Increase the first and last x by 0.99999 δ. At candidate rate h choose two vectors in the sky plane,

    A = sinh(h x₁) (1,0),
    Z = sinh(h x₇) (15999999,8000)/16000001,
    B = [Z − A cosh(h(w−u))] / sinh(h(w−u)).

The second direction is a unit vector, distinct from the first. Evaluate a single interpolating path and its implied half-time at every midpoint,

    t = h(m−u),
    W = A cosh t + B sinh t,
    y = asinh(|W|)/h.

The path has a physical realization on the assumed geometry. In the [hyperboloid coordinates](README.md#what-the-receiver-needs) with home time origin u, take

    Y(t) = (sinh t, W, cosh t) / √(1+|W|²).

This has unit spacelike norm. The fixed plane spanned by (0,A,1) and (1,B,0) contains a timelike vector since |B| < 0.00175. Its intersection with the hyperboloid gives the free worldline. The ratio of the time and last components is tanh t, so the points occur in order. The second component of B exceeds 0.0000094 while the second component of A vanishes. Thus the motion really changes bearing. The dot products with home at times m−y and m+y both equal cosh(hy)/√(1+|W|²) = 1, giving the two null legs. In the frame boosted to m the reflection has zero time component between the home events at opposite times.

All fourteen reconstructed timestamps on each path are inside the corresponding boxes, with absolute offsets below 0.999991 δ. Raising h by one grid step and repeating the same endpoint prescription misses the fourth return. That control rejects the construction at the higher rate. The [triple bound](README.md#seven-actual-tags-on-the-registered-apertures) independently excludes **every** path there and above. This checks the resolving power of the timing comparison under its hypotheses. It supplies no evidence that a productive acknowledgment in the archive was a prompt reflection or that hand radians are seconds.

From the research root with mpmath installed, replay the interval tests and compare the displayed values.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.sky_radar
python3 -B -m "$m.witness" | diff - model/candidate_laws/reciprocal_seam/openwave/row_28/sky_radar/witnesses.json
~~~
