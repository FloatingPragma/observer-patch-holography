# Three phase readings through a ringing aperture

**All eight links transfer the same three phase samples with a
calibrated receiver.** Loop 2, including observer 0, needs two previous
six-side reports for this comparison. Loop 18 needs one. A simple sum
fails at the second reading. The calibrated filters still ring on the
fourth. The frequency transfer here concerns the recorded pulse shape.

[Reader](read.py) · [Coefficients and gains](record.json) ·
[Independent chirped signal](test_bands.py) · [Optical question](../README.md)

## When does the received phase compare frequencies?

Make three matched real launches with one envelope and tags
1, cos φ, sin φ. Name the signed mean responses I, X, Y.
On a direct ray carrying these tags with the same multiplicative
gain, even one varying with arrival time, I² = X² + Y². Taking
the argument of (X+iY)/I cancels the envelope, gain and sign.
Use nonzero I, one known path per trial and an independently
bounded phase advance of less than π in magnitude per sample.
The comparison concerns a signal carrying a phase. Identifying it
with light frequency requires a common phase transport law.

At three equally spaced times about a marked event take the unwrapped
outer phase difference divided by twice the spacing d. For a quadratic
phase this gives the instantaneous angular frequency at the event
exactly, including a linear chirp. If the third derivative has
magnitude at most M and each phase error at most δ, Taylor's theorem
bounds the error by Md²/6 + δ/d. Divide the resulting positive intervals
at reception and emission to bound the frequency ratio on that leg.
Without this smoothness or another calibration the finite interval
measures a mean. In particular it cannot assign that mean to the leading
edge. The [two-leg factor](../README.md) uses relay over tip on **both**
legs. A calibration multiplying the relay frequencies by g therefore
enters as g². Cancelling amplitude does not calibrate the relay clock.

## The actual eight comparisons

Use the [four marked windings and two listening loops](../flashes.py)
of the Level 202 survey. Launch one at a time. The matched pulse
records are linear combinations of unit releases at three successive
appointments, normalized per unit drive. Multiplying by 25 clears the
denominators. These are commissioned electric contrasts with zero
magnetic increment at each write. After the final write the field runs
freely. Both survey hashes are in the receipt. At every step through
comparison seven, both incident faces of each previously active seam
are known, so these prefixes hold on every c2 completion. Use the
continuing c3 schedule, with no claim on proper time.

The first change after a single launch is at comparison four. Let Hⱼ
be the four by six matrix of signed side changes j comparisons later,
one row per launch loop. Set negative subscripts to zero. For the sum
of the six sides let a and b be the H₀ and H₁ sums for one launch.
On the second reading of a constant-envelope packet advancing by angle
α the three tags give

    I = b+a,    X = b+a cos α,    Y = a sin α.
    I²−X²−Y² = 2ab(1−cos α).

The fractional shortfall divided by I² is 4.24–4.73% across the eight
links at cos α = 4/5, and doubles at cos α = 3/5. These readings mix
two ages of the signal. Assigning a different redshift to a single
pointwise ray cannot produce that deficit.

## Minimum memory for one common linear reader per group

Fix m and define Rⱼ = [Hⱼ Hⱼ₋₁ … Hⱼ₋ₘ]. The same real coefficients w
weight the current six reports and m previous sets at every appointment.
Require R₁w = R₂w = 0 and **all four** entries of R₀w nonzero. These
conditions are necessary by applying unit impulses. By superposition
they suffice to reproduce any three samples from each individual link
up to its fixed gain. For simultaneous sources the result is their
weighted sum. The reader does not identify four unknown amplitudes.

| Receiver | m | Rank of stacked R₁,R₂ | Rank adding R₀ |
|---|---:|---:|---:|
| 2 | 1 | 8 | 8 |
| 2 | 2 | 8 | 10 |
| 18 | 0 | 6 | 6 |
| 18 | 1 | 8 | 11 |

Equal ranks force every gain to vanish, including for shorter readers
by padding with zeros. For the successful lengths the receipt gives
explicit witnesses from a rational nullspace basis. Their absolute
coefficient sums are one. The smallest absolute gain exceeds 1.95×10⁻⁸.
With exact calibration, errors of at most 10⁻¹⁰ per normalized side mean
perturb the two quadratures by at most √2 times that bound in norm.
The envelope sign is unchanged and the phase error is below 0.008 radian.
The [first-angle budget](../README.md) of 1/40,000,000 would not certify
that precision.

A separate driven recurrence sends the integer triples (5,5,0),
(5,4,3), (5,0,5). All eight filtered records recover the two different
phase increments atan(3/4) and atan(4/3). Neither setting used the
fourth impulse panel in calibration. R₃w is nonzero on every path,
so even a silent fourth appointment would report a residual. This
tests the stated finite window only.

Matching the input phase advances per comparison follows from the
filter calibration. It supplies no independent proper-clock redshift.
The observer comparisons still need a qualified light instrument,
proper clocks and a distance standard for the vacuum inference.

Run from the repository root.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance.bands
d=model/candidate_laws/reciprocal_seam/openwave/row_28/aperture_distance/bands
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
~~~
