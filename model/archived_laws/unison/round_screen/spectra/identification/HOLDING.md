# Which clock is read when a load arrives?

**2a · The destination's wait predicts the sign.** On level 4 of
Unison Arc, 697 matched pairs of transfers give opposite signs in
the order predicted from that wait. Even after matching a preceding
transfer the prediction holds for 25 vacancy pairs and 59 double
pairs. The hand can read the receiving home differently on two
arrivals with the same recorded transfer history over these slots.
Arc is the reference law. The final law has not been found.

[Matching rule](holding.py) · [Turn comparison](load_phase.py)
· [Independent checks](test_holding.py) · [Pair population](INVENTORY.md)

## 1 · Use each active reading once

Use the [twenty unforced deliveries](archive.py) on complete spheres
at levels 0 through 4. Home 0 compares with home 19, 79, 319, 1279
or 5119 respectively. Keep the 621,680 active signs from preparation
through settlement. The [trigger](../../../versions.py) is a change
at any contact. A reset begins a new interval. The corresponding
pulse bookings have identical active signs, verified from the pinned
file digests and the arrays. Count only the quiet copy. Exclude local
seal readings.

Use the [archive layout](README.md) with both manifests, each run's
manifest, the three input files under the unforced booking and the
pulse booking's versions file. The [release check](archive.py)
binds each run manifest, receiver pair and active digest. The
SHA-256 pins are
`b993374aed660ec108de2ee7f9c03019fa8fc00ec03f03fe010230543b11d621`
for `20261218-unforced-v1` and
`a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8`
for `20261218-spectra-v1`. From the repository root run

~~~sh
python -B -m model.candidate_laws.unison.round_screen.spectra.identification.load_phase "$ROOT"
~~~

## 2a · Test a carried reading against a local one

Find a transfer between a single and a vacancy or double. Require
each endpoint to change in just one slot. Within each booking match
direction, addresses, transferred load, sender's wait and all six
contact words. At destination h the calibrated plus probability
after d local writes is
\[
  p=(1+\cos(d\pi/6+(h\bmod 2)\pi/2))/2.
\]
Pair the first predicted certain plus with the first predicted
certain minus, then the second with the second, and so on. Actual
signs stay hidden until pairing ends. For the two-transfer check
also require arrival at the sender in the preceding write, three
distinct addresses and a previous trigger at the final destination.
Match the previous transfer's six words, addresses and sender wait
as well. The two comparisons may reuse signs.

On L4-2805 the vacancy route 2846 to 2847 to 2845 ends at labels
26 and 85 with waits 9 and 27. The double route 107 to 106 to 109
ends at labels 105 and 553 with waits 81 and 3. In both pairs the
first sign is plus and the second minus.

| Level 4 comparison | Eligible arrivals | Pairs | Both signs right | Lower limit on difference |
| --- | ---: | ---: | ---: | ---: |
| One transfer | 113,671 | 697 | 697 | 0.9901 |
| Two, vacancy | 14,015 | 25 | 25 | 0.7419 |
| Two, double | 21,377 | 59 | 59 | 0.8862 |

Let D be the mean difference of plus probabilities in the paired
order. Given the design and independent signs, the probability of
all hits in N disjoint pairs is at most \(((1+D)/2)^{2N}\) by
arithmetic and geometric means on the 2N hit probabilities.
Invert at 0.001, returning the full range on any failure. A sign
law using only the matched information has D equal to zero.
Longer histories, other detector inputs and different hand
mechanisms remain possible. The [reverse check](test_holding.py)
starts at the destination and inverts every sign as a control.

## 2a · Separate waiting from the final contact

For each level and opening load q allow the angle
\(n\omega_q+\lambda_q\), with n silent writes before a trigger
and a free turn on that trigger. The opening load stays unchanged
during silence. Use all active signs. The fixed reference has both
angles per write equal to \(\pi/6\). There were no impossible signs
under that reference. Any such sign would leave every angle in
the comparison and refute the exact reference.

Keep likelihood at least 0.001 times the reference over both angles
in \([-\pi,\pi]\). The probability of removing the true pair is
at most 0.001 under this sign model by the likelihood ratio bound.
For the 15 turn and 15 paired comparisons the union bound gives
at least 97% simultaneous coverage for this family alone.

The [reader](load_phase.py) bounds log likelihood on each rectangle.
Absorb a negative sign by shifting the basis by \(\pi\).
For half widths w and h add \((nw+h)^2/4+10^{-12}\) to the central
hit probability to bound the Taylor remainder and allow rounding.
Use the tangent of log there, or the constant zero if this upper
point reaches one. Sum slopes before maximizing the common linear
term. Keep every surviving rectangle, with a further \(10^{-6}\)
log allowance. The bounds are numerical.

| Level 4 opening | Signs | With a silent write | Outer band for quiet radians per write |
| --- | ---: | ---: | ---: |
| Vacancy | 84,437 | 11,017 | 0.4847 to 0.5646 |
| Single | 336,123 | 278,796 | 0.52349 to 0.52364 |
| Double | 121,461 | 15,990 | 0.5000 to 0.5615 |

On these branches the mean vacancy and double turn less the single
turn lies between −0.03124 and 0.03948 radians per write. A common
quiet turn remains possible. Adding whole turns preserves the
predictions. The data supply no resolved excess phase to identify
as a rest energy. The [Loom arrival comparison](../../../../../candidate_laws/unison_loom/ARRIVAL_PHASE.md)
uses a different law with exchange of hands. The two sets of
records have separate calibrations.
