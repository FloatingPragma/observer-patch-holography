# The pulse can return a coherent pair

**Two visits to the same field restore the full sign comparison.**
The first visit alone leaves a mixed pair. Swap the two visitors,
ask exactly the same question and swap back. On double success the
original pair is pure again. No one measures the field amplitude or
sends an exposure command. The pair returns as often as the home
counts allow. Using fresh fields with the same statistics gives
the same return frequency and a different joint sign.

This is a simulated follow-up to [catalogue event 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251).
It uses a free flight followed by a booked terminal test. A second
test grants a stronger meter during flight. Neither test establishes
an elapsed proper time.

[Question](DESIGN.md) · [Two visits](read.py) · [Frequencies](record.json)
· [A return impossible on the blank](dark.py) · [Bounds](dark.json)
· [Independent controls](test_pair.py) · [Scalar checks](Pair.lean)

## Four colours and two flags

Use release `20261203-electric-seams-v1`, Level 202 run
`level202-r3000`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The replay checks both survey manifests, the path and the terminal
[transfer receipt](../../../../record_ball/recovery/vacuum/ray/transfer/record.json).
Use the same 27 faces, the −3 launch at 71 and a matched omission.
Hold the other launches fixed. Take the displaced c5 ground and the
two appointments at the first local changes. All fresh preparations,
frames, routing, parking, flags and terminal comparisons are supplied.

Use the [two-pair preparation](../../../../record_ball/area/README.md)
on k, a, b, j at 1597151113, 1597151118, 1597151106, 1597150785.
Observer 0 is a. Start with R,A,A,R in the [calibrated triplet](../../../../record_ball/recovery/reference/README.md).
These are two orthogonal colours of charge +1 in thirds. Half
exchange k with a, and b with j. Fully exchange a and b. In row
order AA,AR,RA,RR at k,a and column order AA,AR,RA,RR at b,j
the only nonzero entries of the pair table are

    (AA,RR) = (RR,AA) = 1/2
    (AR,RA) = i/2      (RA,AR) = −i/2.

Compare AR and RA as the two logical signs on each side. This code
has weight 1/2. Record all outcomes. To read the weight, count
unlike colours at home. For interference on the code use the logical
X = (X⊗X + Y⊗Y)/2, which exchanges AR and RA and vanishes on the
other orders. Its joint product is a sum of four ordinary product
comparisons on matched copies. This avoids a preliminary measurement
of which order a pair occupies.

Follow the [charged route](../../../../record_ball/recovery/vacuum/ray/transfer/README.md#what-produces-the-flag).
At the receiver b is next to j. First compare j with the weak stock
in the two possible orders using the registered splitter and electric
action. A pass keeps the weak stock at its original end. On a pass,
fully exchange b and j, repeat the comparison, then exchange back.
Read the order flag each time and stop on a failure. The additional
full exchanges carry no flux because both visitors have the same
charge. The face advance is parked throughout the terminal test.
No second field preparation enters the main comparison.

## Why the second pass works

For any electric reading F the two pass amplitudes are a(F) on A
and r(F) on R, with |a| = 1. Apart from a constant phase, r/a is

    g(F) = (1 + iᵏ exp(2iF/27))/2,

with k = 0 for the plain setting and 1 for the quarter turn.
The [ground calculation](../../../../record_ball/recovery/vacuum/ray/transfer/ground/README.md)
fixes the field moments. Set S = ⟨|g|²⟩ and m = ⟨g⟩.

After the first pass the home counts per initial code trial are
(1,S)/2. Any balanced subset can therefore have weight at most S.
The pair restricted to its two populated orders has determinant
(S−|m|²)/4, strictly positive for a fluctuating g. After two passes
the two amplitude factors are ar and ra. They commute as functions
of the same electric observable. Hence both logical orders multiply
**the same field vector**, even on a purification including the
unobserved field. Tracing out the field leaves exactly S times the
original pure logical pair. The joint logical X product is −1 on
these returns, or −S/2 per original start. Each first-failure class
removes just one home direction. The end point saturates the
[balanced continuation bound](../../../../record_ball/recovery/README.md).

| Setting after release | S on blank | S on live | Change | Joint X with fresh fields, given return |
|---|---:|---:|---:|---:|
| Near 51, count 2, plain | 0.994393325 | 0.994391464 | −1.861 × 10⁻⁶ | −0.994393 |
| Far 1, count 3, plain | 0.994322069 | 0.994322046 | −2.297 × 10⁻⁸ | −0.994322 |
| Near 51, count 2, quarter | 0.5 | 0.501356359 | +0.001356359 | −0.988880 |
| Far 1, count 3, quarter | 0.5 | 0.499849315 | −0.000150685 | −0.988705 |

These are calculated probabilities. Errors below 0.000075 per code
rate separate both quarter-turn changes. An error below 0.0027 per
conditional joint X separates the shared and independent predictions
in all four comparisons. For independent fields the two frequencies
stay equal to S/2 per code order. The off-diagonal magnitude drops
to |m|²/2 and the conditional correlation becomes −|m|²/S.

**An independent direction.** Start with the first pass. Remove only
trials that both pass the second test and show a chosen transverse
partner sign. Keep second failures in this comparison. One may
distinguish the two transverse Y signs by a half exchange on b,j
and the order readout. For the shared field the removed home table
has trace S/2 and zero determinant. On independent fields its trace
is identical and its determinant is (S²−|m|⁴)/16, positive. The
common field therefore allows an extremal transverse cut even though
the first pair alone is mixed. This gives no general synthesis of
arbitrary future cuts on that mixture.

**Can this be one repeatable clock tick?** Put q(F) = |g(F)|².
Two cycles on the same parked field give ⟨q²⟩, exceeding S² by
the variance of q. The successful first cycle changes which fields
are sampled. At Near in the quarter setting the successive conditional
fractions are 0.501356 and 0.512353. At Far they are 0.499849 and
0.511017. Equal work in these two cycles fails the equal logarithmic
interval test. Resetting the field between complete cycles would
supply another clock convention.

## When could a return by itself certify the launch?

Take the [larger receiver](../../../../record_ball/recovery/vacuum/ray/first/README.md)
with access to the local history only since release. Require the
whole balanced return to be impossible on the blank. It is itself
a dark effect, so through count 23 its live probability must be
zero. At 24 one oscillator separates as vacuum |0⟩ on the blank,
and |L⟩ = √(1−p)|0⟩ + √p |e⟩ on live trials, with e normalized
and orthogonal to the vacuum. The remaining factor has common
support. A positive effect vanishing on the entire vacuum block
can succeed with probability at most p.

Use a controlled pass. On A do nothing. On R take the nonvacuum
projection as pass. Reuse the oscillator for the complementary visit.
On double success each logical order applies the projection once,
so the pair returns coherently with probability p. This is optimal
in that apparatus. The first pair is mixed on the live trials. A
further device can even make it pure. Follow the R pass by a unitary
taking e to L. Equivalently the pass on the occupied span is
|L⟩⟨e|. This uses the calibrated signal mode and its live displacement.
The blank never passes on R. Both coherent controlled operations
are extra apparatus. The [matrix check](dark.py) evaluates them
on the exact two-dimensional span.

| Receiver | Earliest count | Optimal live return per code trial | Central log interval |
|---|---:|---:|---:|
| Near 1597173411 | 24 | 0.00600031–0.00600036 | 5.11593–5.11595 |
| Far 1597173328 | 24 | 0.00128218–0.00128219 | 6.65918–6.65920 |

The [two-turn consequence](../turn/TWICE.md) predicts a Far to Near
central duration ratio between 1.30165 and 1.30166 **if** these
balanced records belong to that physical order. Both detector ages
are 24. Field age alone cannot realize the ratio on one scale.
A dark return can miss the source. The [certain identification](../returns/flight/README.md)
asks for a decision on every trial. Both differ from a direct change
in probability at 2 and 3. None gives a proper second or an absolute
area. The physical path and clock identifications for Λ are open.

From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization/pulse/pair
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.pair
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m "$m.dark" | diff - "$d/dark.json"
.venv/bin/python -B -m pytest -q --runxfail -W error -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Pair.lean")
~~~
