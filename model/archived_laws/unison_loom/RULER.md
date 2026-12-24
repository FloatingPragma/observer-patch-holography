# A three-dimensional ruler made from Loom loop readings

**2a · Observer measurements.** How well can a receiver distinguish
two nearby preparations by their answers to one question? On Loom the
best possible single question gives a locally round three-dimensional
metric. This is an exact property of a calibrated family of conditional
response distributions. A separate check asks how accurately that
family predicts the noisy readings in the eight settled histories.

[Plan and scope](RULER_PLAN.md) · [Reader](ruler.py) · [Measurements](ruler.json)
· [Tests](test_ruler.py) · [Lean proof](Ruler.lean) · [Without phase](BLIND.md)
· [Entropy and volume](RIM.md)

## What a receiver does

**1 · Repair and 2b · agreement.** Keep the [law](law.py) and the
[eight deliveries](manifest.json) unchanged. Homes 0 and 79 on L1 or
0 and 319 on L2 agree on the active prefixes. Use the first active
origin write, before the electric update. Match each hexagonal
corner by its six incident edges. A home can repeat this calculation
after exchange. The local index orders reports. No comparison uses
a simulator step for elapsed time.

The opening comparison on each edge has two measured sides. Their
difference, multiplied by \(\sqrt{s}/2\) with \(s=1/3\), is a
standard normal innovation. Its sign decides a transfer on an odd
pair. Its value sets a port turn. Split the six turns into two ordered
triples. Remove the known scalar phases of the two-level blocks and
reverse the second path. The two results have real quaternion
coordinates \(x,n\) on the unit three-sphere. Write \(\varphi\) for
the sum of the six oriented innovations. The [port calculation](AXES.md)
gives the detector law for the independently reported complex trace b,

\[
 E[b\mid\text{settings}]=2e^{-i\varphi/2} n\cdot x,\qquad
 Y=\Re(e^{i\varphi/2}b)\sim N(2 n\cdot x,1/s).
\]

The orthogonal component has mean zero and the same variance. The
[tests](test_ruler.py) multiply the original five-level pulses directly
and replace the recorded detector by zero. The settings survive the
replacement and the score favours the null. No private links are used.

## Why three dimensions appear

Use the single-question prescription of **prop:ruler** in the
[spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).
A question fixes n. Give the calibrated answer Y with probability q
independent of the displacement, otherwise a blank. Keep the count of
offers. Set \(q=1\) for the complete loop archive. The [gate](RIM.md)
gives another reader with variable q. For \(d x\perp x\), the score
of an answer is \(2s(Y-2 n\cdot x)n\cdot dx\) and that of a blank is
zero. Integrating its square gives

\[
 I_n=4sq(n\cdot dx)^2,\qquad
 \sup_n I_n=4sq\|dx\|^2.
\]

Choose n along the tangent. The [inverse construction](AXES.md)
shows joint support of the two settings across the twelve path orders.
A given ring need not supply every question. Arbitrarily close settings
have positive probability in the ideal continuous model. This gives
a supremum over the supported family. One random question has rank at
most one, and no home chose the samples to maximize information.

For \(x=(\sqrt{1-|u|^2},u)\), \(r=|u|=\sin\chi<1\), set
\(a^2=C L^2 q\) where L is a choice of length unit. Then

\[
 d\ell^2=L^2\sup_n I_n
 =a^2\left(|du|^2+\frac{(u\cdot du)^2}{1-|u|^2}\right)
 =a^2(d\chi^2+\sin^2\chi\,d\Omega^2).
\]

[Ruler.lean](Ruler.lean) proves the Gaussian integration, maximum,
support limit and chart formulas with \(C=4s\). The receiver removes
a phase computed from the settings. We differentiate the resulting
conditional Y distribution. The full records also tell us the settings
themselves. The formula does not describe information from observing
those settings, or from a raw complex trace with a varying phase.

**Independent check on that convention.** Discard phase completely.
The [magnitude reader](BLIND.md) still gives the same local geometry,
with \(C\simeq0.284731\) from numerical quadrature. It identifies
antipodes. Its global space is real projective three-space. The
magnitude likelihood gains 4.81 nats over a refitted constant on L2,
1.84 without its longest history. On L2-9093 the constant wins by
1.15. Each scale belongs to a specified instrument.

## What happened on the actual openings

All comparisons here reuse existing reports. Each entry is a conditional
log likelihood gain in nats over the named change, at the original
noise calibration. Reverse reverses each triple. Omit drops the
indicated vector component of the dot product. Flat replaces the
scalar height \(x_0\) by one on the positive hemisphere, keeping the
three vector terms. Squared uses \(x_0^2\) in its place.

| Panel | All | Reverse | Omit 1 | Omit 2 | Omit 3 | Hemisphere | Flat | Squared |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| L1 | 120 | 2.91 | −1.68 | 4.25 | 2.13 | 117 | 5.11 | 0.57 |
| L2 | 600 | 9.12 | 8.91 | 8.16 | 2.64 | 583 | 23.21 | 9.37 |
| L2 without L2-6093 | 450 | 6.31 | 2.67 | 5.35 | 0.55 | 440 | 16.69 | 6.49 |

On L2 the two sums of squared residuals divided by variance are
624.17 and 616.53 for 600 readings each. Free gains on the four
terms are 1.068 ± 0.067, 1.014 ± 0.235, 0.988 ± 0.241 and
0.659 ± 0.247. Fitting a constant height term, three transverse
gains and a gain on \(2n_0(x_0-1)\) gives 1.001 ± 0.227 on the
last term, 0.974 ± 0.266 without L2-6093. Errors are conditional
standard errors. Ring settings can overlap. Their detector errors
are independent given the settings.

For a general bilinear response \(2x^T Bn\), the 16-column design X
has full rank. If B has rank at most three, it kills a unit vector.
Thus \(\|I-B\|_F\ge1\). Each fixed such B has expected log loss
relative to the nominal model at least \(s\sigma_{\min}(X)^2/2\),
2.78 nats on L2. This is a design bound. It gives no rejection of all
refitted lower-dimensional descriptions.

## What a spacetime inference would add

The [continued measurements](LAPSE.md) test a signed return and its
square through 24 writes. The [local counter](TICK.md) gives the
relative rate \(\sqrt{1-r^2}\) under repeated fixed magnitude at
radius r about a fixed question. This conversion is a choice. To use
**thm:fisher-static-patch**, one must identify preparations with
locations, the ruler with proper distances there and such rates with
proper clock comparisons of the same stationary observers. Then
\(R=a r\) gives the static-patch form with lapse
\(\sqrt{1-R^2/a^2}\). Independent signal returns, an expanding
distance history and a regional stress response remain open. Averaging
many varying settings supplies none of these identifications.
