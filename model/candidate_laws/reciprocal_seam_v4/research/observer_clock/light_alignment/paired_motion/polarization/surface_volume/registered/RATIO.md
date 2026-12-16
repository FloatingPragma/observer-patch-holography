# Which charged reading survives a change of clock?

**Two ratios can be compared without synchronizing the four
contact holders with the two surface readers.** On the supplied
apparatus all six crossings agree with both contact channels.
The intervals allow a relative discrepancy below 1.61% in
magnitude on every comparison. The conclusion depends on the
chosen transfer of the electric and relay strengths.

[Readings](ratio.py) · [Delay and scale controls](test_ratio.py) ·
[Free threshold](THRESHOLD.md) · [Signed crossings](MOTION.md)

## 2a · A contact ratio without a frequency branch

Use the [four-holder release](../../../../../../../openwave/row_23/transfer_scale.md)
at A, B, C, D = 1597177764, 1597177784, 1597177736, 1597177739.
Use the [same run and manifest](README.md#2a--what-do-the-readers-measure).
A and D record a lower at either end after two and four
continuing writes. On fresh copies prepare O or (O+I)/√2 in
each reflection parity with the matching electric fields.
The sign between the two terms is calibrated. For each stop
write the two rates in the order superposition, O and double
them minus one to get (x,z) then (u,w). Keep every attempt.

In the [two-order model](../../../../../../../openwave/row_23/price_bound.md),
put Y = g sin(v)/v and Z = 4χ sin(v)/v with v² = g²+16χ².
The stationary diagonal delay can differ between parities.
The two-stop rotation identity gives

    1−z = 2Y²,         u+x(w−z)/(1−z) = −2YZ.
    ρ = χ/g = −[u+x(w−z)/(1−z)]/[4(1−z)].

This needs a resolved departure and a repeated lossless
channel. It works for either sign of sin(v). The conjugate
period with reversed delay and v replaced by π−v gives
identical real-input records when 0<v<π. The separate
strengths can differ by a common factor. Their ratio agrees.
Tests also pass beyond the first period and at negative χ.

## What survives at the two surfaces?

Use the neutral relay success probability p and its rate
prescription w = g p² times the measured multiplicity.
Here p = 1/4. Compute the [neutral integral](../matching/THEORY.md)
with weights divided by g. This gives j = g J because the
neutral symbol is linear in all rates. The numerical bracket
is 1.28576 to 1.29786. Use the split-terminal price m = 3χ.
On the refinement the limiting rest term is b β + x₀ X with

    k = x₀/b = m J = 3ρ j,       M/g = 3ρ/√(1+k²).

A common change of all rates cancels. The equality between
the local contact ρ and the one used for propagation is an
explicit physical hypothesis. In particular a change of g
that also changes p need not preserve j. Observe p separately.

Observer 0 at 1597151118 and home 1597151106 re-read the
two signed imaginary responses on each of the three faces.
The first probe has expectation one on β and zero on X.
The second has the reverse expectations. Both have zero
expectation on the derivative matrices. At matched windows
their responses are −b S and −x₀ S for the same real scalar
S. Divide the second by the first to measure k. Unknown
duration, common gain and shell normalization cancel if
the first response interval excludes zero.
A phase error that mixes the real and imaginary responses
or a relative gain change can spoil this cancellation.

The inferred surface ratio is k/(3j). The corresponding
threshold in local exchange units is k/(j√(1+k²)).
Here are the outward ranges before intersection. Each
surface row covers both homes.

| Measurement | χ/g | M/g |
| --- | ---: | ---: |
| Even returns | .0117772–.0118013 | .0352945–.0353673 |
| Odd returns | .0117724–.0118062 | .0352799–.0353819 |
| 14 to 5 | .0116574–.0118182 | .0349359–.0354182 |
| 0 to 8 | .0116235–.0118690 | .0348342–.0355704 |
| 6 to 0 | .0116173–.0118596 | .0348157–.0355423 |

A common 25% price increase on just the surface side
misses every comparison at fixed relay law. A terminal
cost made uniform over the fine positions predicts zero
mixing, also excluded. The comparison retains the
[contact tolerance](../../../../../../../openwave/row_23/price_bound.md)
of .00001 per rate and the existing [crossing count
bounds](README.md). It uses 160-bit ball arithmetic after
the numerical integral, with an additional .000000001 on
each side of that integral. The numerical pad has no
formal rounding proof. These are reanalyses of the same
simulated trials. They add no independent held-out data.

The ratio test does not fix a clock in seconds. It still
needs the two surface probes to use the same release,
window and reference phase. The [matched clock check](../../../../../../../openwave/row_27/matched_rate.md)
also leaves transfer of material rates to field appointments
open. Neither check supplies the origin of the refined
three-dimensional contacts.
