# Two fixed reports give opposite curvature slopes

**2a · Observer comparison.** Use marker 5, zero initial GH flux and the
[cut 12 positions](source_metric.json) on the nine-holder guide. G and H
keep the [four-basis lottery](relay_entropy.md) record W. They disclose
either W directly or one randomized bit with the probabilities below.
Both rules are fixed across all settings. They can be applied after
reception on the very same trials. No position outcome is merged.

| Pr(+ given same) | Pr(+ given different) | Scalar at the centre | Slope per unit s | Enclosed slope |
|---:|---:|---:|---:|---:|
| 0 | 1 | −331.822 | −497.326 | (−820, −170) |
| 1/4 | 5/8 | −204.902 | +1469.670 | (900, 2040) |

The metric here is the information gained by revealing the bit, divided
by a constant specified at the reference. The signs persist without that
constant. They concern the scalar curvature of this information metric.
They do not reverse the measured GH entropy derivative or the derivative
of any one prescribed report. See [report conventions](source_arms.md).

## Independent calculation

Write \(t=s-1/3\), \(w=2/3+4t\). Let \(S,D\) be the position laws
conditional on same and different names. From stored low and high rates,
\(S=(3P_{lo}-P_{hi})/2\) and \(D=P_{hi}\). For channel probabilities
\((a,b)\) in the table use

\[
 P=(1-w)S+wD,\quad J_+=a(1-w)S+bwD,\quad J_-=P-J_+.
\]

Set \(l=a+(b-a)w\), \(c=(b-a)w(1-w)/4\) and
\(V=c^2/[l(1-l)]\), the variance of the two label-conditioned dial
means. Freeze \(V_0=V(0)\), respectively \(1/72\) and \(1/576\).
For each position take the three coordinates
\(2(\sqrt{J_+},\sqrt{J_-},\sqrt P)/\sqrt{V_0}\) with signs \((+,+,-)\).
Their signed differential Gram matrix gives joint Fisher minus position
Fisher divided by \(V_0\). The [direct calculation](fixed_label.py)
applies the Gauss contraction to these coordinates, keeping those signs
in every ambient product. The induced metric is positive definite at
the test point.

For error bounds cancel the common terms first. With \(u=\partial_s P/P\),
the posterior is \(f=J_+/P=l+c u\). The conditional Bernoulli angle
\(2\arcsin\sqrt f/\sqrt{V_0}\) has squared derivative in \(u\) equal to
\(c^2/[V_0 f(1-f)]\) and second derivative divided by first equal to
\(c(f-1/2)/[f(1-f)]\). Substitute this angle for the score in the
[weighted contraction](source_bounds.md), keeping the position weights
and their derivatives. Both calculations agree within \(10^{-16}\) at
the central input table. The [intervals](fixed_label.json) allow errors
of \(10^{-10}\) per raw frequency and \(5\times10^{-9}\) per squared
launch norm, at fixed channel calibration. They are sufficient tolerances
for the ideal predictions. No sampling accuracy is assumed.

**Scale control.** Dividing the metric by the running variance rather
than its reference value multiplies the scalar by \(V/V_0\). At zero
the slope therefore acquires \(-6R\) or \(-12R\) respectively. Both
slopes then have positive enclosures, (1100, 1900) and (3200, 4650).
This distinction matters when a detector is recalibrated. The
[shape test](fixed_shapes.md) removes isotropic scale drift.

**2b · Limit.** Neither the marginal source nor its entropy selects one
of these reporting rules as a physical ruler. The test concerns the
identification of area, with no inference of a change in proper volume
or acceleration.

Run both checks from the repository root

```sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -m "$m.fixed_label"
python -m "$m.fixed_shapes"
python -m pytest -q --pyargs "$m.test_fixed_label" "$m.test_fixed_shapes"
```
