# When does the measured transfer act?

**2a · One full turn per transfer.** An independent
clock test uses the change of a loop reading between
two writes. On these journals the ideal measurement
law can distinguish any loss of exposure to a transfer
under the common start hypothesis below. The actual
noisy readings have much less resolving power.

**2b · The appointments can still take time.** Start
each seam's drift at its own comparison. Use the
endpoint that the previous comparison predicts. This
gives a causal order for the gauge and hand measurements
on each of three different scale histories.

[Observer forecasts](IMPULSE.md) · [Plan](IMPULSE_PLAN.md) ·
[Lean implications](Impulse.lean) · [Checks](test_impulse.py)

## 1 · A finite comparison of possible measurement laws

Use all consecutive active openings from the
[eight delivered ledgers](manifest.json). Transfers on
the last active label have no following turn reading.
Condition on the contrasts and ordered gains J. Keep the
electric meter, the opening kick and the doublet determinant.
Let each turn have an unknown common positive coefficient
d within that write. A transfer on seam e can arrive
a fraction \(τ_e\in[0,1]\) late, even a different
fraction on every occasion. It contributes to closing
electricity but misses that part of the integrated turn.
No unobserved compensating central force is allowed.

The noiseless central electric reading after the kick is x.
Write C for the signed ring incidence and D for the doublet
trace mean. The [determinant identity](PHASE_STEP.md) requires

\[
 D_{n+1,f}\overline{D_{n,f}}
 \exp\{i d [C^T(x-τJ)]_f/2\}\in\mathbb R .
\]

Here τJ is componentwise. This test allows arbitrary
real trace heights, including negative ones. Equality
of conditional measurement distributions requires the
same electric and trace means.

**Determine d before testing the delays.** At two corners
with no incident transfer, equality requires
\((d-1/3)[C^Tx]_f\in2π\mathbb Z\). Use the
[analytic argument](PRODUCT_CLOCK.md) restricted to
these quiet corners. Freeze the ledger and differentiate
the two circulations at zero first contrast. Use the first
seam on the first quiet corner and the last seam on the
last quiet corner of the first write. Keep those two
directions for all labels of that history.

The [integer enclosures](product_rank.py) find a nonzero
two-row minor on quiet corners at **every one of the
412 intervals**. The smallest ratio of central determinant
magnitude to error bound exceeds \(2^{228}\).
At zero the doublet magnitudes are two. Thus neither a
zero trace nor any fixed nontrivial integer relation
can hold identically. Zero is an analytic test argument.
The continuous preparation in an admitted sign region
avoids the countable union of these zero sets almost
surely. The [winding implication](ProductClock.lean)
gives d = 1/3. No arithmetic independence is attributed
to floating point readings.

**Which delays could cancel?** At every corner the
remaining difference divided by three has magnitude at
most 6/3, below a full winding. Thus \(C^T(τJ)=0\).
Orient the corner columns coherently on the sphere.
On each active seam multiply its row by J. The resulting
matrix A has a −1 at the tail and a +1 at the head of
an arrow between corners. Missed fractions form a
nonnegative flow with zero divergence.

The [height calculation](impulse_order.py) assigns an
integer H increasing by at least one on each arrow.
For residual \(r=A^Tτ\) the [finite bound](Impulse.lean)
is \(\sum_e τ_e\le H^T r\). At zero residual every
active delay vanishes. Strong components provide an
independent check. The [evidence](impulse_order.json)
lists the quiet pairs and bounds by write.

| Histories | Intervals | Transfers | Independent undirected cycles | Directed cycles |
| --- | ---: | ---: | ---: | ---: |
| L1 | 54 | 609 | 13 | 0 |
| L2 | 358 | 5,845 | 108 | 0 |

The absence of directed cycles depends on the records.
A [legal one-pass control](test_impulse.py) starts with
load two around one corner and zero elsewhere. Keep
each odd surplus where it was. The boundary currents
are a gradient, so equal delays on that cut are invisible
to this phase test. This control is a construction,
separate from the eight settlements.

## 2a · What the actual measurements distinguish

First use the [two noisy meters](impulse_phase.py).
The [travel chart](travel_chart.json) supplies an
appointment fraction s on each seam. On the steady
chart take \(X=C^T(sJ)\). For a common fraction α
of these delays, compute the imaginary part of

\[
 X_f b_{n+1,f}\overline{b_{n,f}}
 e^{i(c_f+o_f)/12-iα X_f/6}.
\]

Here b is the measured doublet and c and o are the
closing and next opening circulations. The [symmetry
test](PHASE_STEP.md) conditions on the transfers, sums
corners within a label and uses alternating labels to
avoid repeated traces. No link prediction enters.
The [results](impulse_phase.json) include all three
period ratios, 1,200 intervals for α and five panels.

* Across L2, 8,464 of 57,996 pairs have nonzero weight.
  The individual 95% outer set is 0 to 0.661, rounded
  outward. The full delay has upper bound 0.003142 on
  the tail probability. Allowing for 15 comparisons
  gives an outer set reaching 0.995.
* Removing L2-6093, using only the first 24 labels or
  using only observer 0's own three corners leaves
  the full delay unresolved. None of these tests
  measures 6,454 separate zero delays.

Next fix the [Loom action](ACTION.md), first contrasts,
gain histories and meter calibration. The
[conditional predictions](impulse_replay.py) change
the turn to \(U\exp[(E-α s JY)/3]\) in the notation
of the action, with E the updated generator. A second
calculation splits the turn before and after the gain.
The two agree within \(1.4\times10^{-7}\) per mean
across the [tested alternatives](impulse_replay.json).

Use loop quadratures through write 60 or the active end.
For observed y, reference a and rival b, put
\(δ=b-a\). Report \(δ^T(b-y)/(\sqrt3\|δ\|)\).
It has unit normal distribution at the rival under
the stated conditional Gaussian meter. Positive values
favour the reference when sufficiently large. The
panels overlap. These are retrospective contrasts.

| Steady chart rival | Write 2 | Through 24 | All tested | Home 0 only |
| --- | ---: | ---: | ---: | ---: |
| Half appointment delay | 0.21 | 69.20 | 164.72 | 23.61 |
| Full appointment delay | 2.33 | 84.38 | 174.34 | 23.92 |
| Earlier display | 6.38 | 41.51 | 61.76 | 8.55 |
| Earlier display and force | 6.38 | 166.56 | 278.64 | 37.49 |

The two earlier readings are defined below. The
large late contrasts depend on precision. Rounding
first contrasts to a grid of spacing \(2^{-16}\)
alone yields 40.26 on the full panel, against 1.04
at \(2^{-24}\). The reference itself gives a
residual sum of squares divided by three of 146,347.81
on 145,152 loop readings, upper tail **0.0134**.
This modest excess remains visible. The first 24
give 0.104. A preference between clocks does not
certify the entire noise law.

## 2b · One starting time or many?

Under a common opening, a hand leaving its home then
meeting another hand at zero delay requires zero
separation. The measured ledgers contain 2,754 home
writes with multiple nonzero transfers in local order.
For fixed homes the union of the forced meetings links
observer 0 to its assigned opposite 208 on each L2
history. Even the shortest chain between any opposites
uses 21 edges. This contradicts the [supplied opposite
separation](CUTOFF.md) under the common start and
immediate flight interpretation. The chain compares
spatial positions across writes. It is no single trip.

**Another clock placement.** On the second
[travel chart](TRAVEL_CLOCK.md) let a seam's turn
start at its own appointment. If the optical period
ratio is q, a fixed optical fraction s has proper
fraction \(P_q(s)=\log(1+(q-1)s)/\log q\), with
limit s. Two consecutive appointments at that seam
are exactly one comoving period apart in proper time.
The optical interval instead scales by q. Identifying
the turn with a fixed multiple of optical time would
force q = 1 in this class.

A loop meets before the adjacent appointments. Each
previous appointment can send the endpoint prediction
immediately after its comparison. The loop uses those
predictions and sends back its force. The [integer
travel checks](travel_chart.py) allow both deliveries
within the cones. The first pulses are prepared before
the timed comparisons. The [ordered calculation](impulse_events.py)
takes later contrasts only at their own slots, reconstructs
the amounts from local loads and checks receipt of both
forces before each appointment. No later contrast or
meter outcome supplies the endpoint.

The earlier display rival advances the link only to
the loop's own proper fraction. Equivalently rotate
the predicted endpoint back by the fraction
\(P_q(s_e)-P_q(s_f)\) of the preceding turn. The
second rival uses these same earlier links for the
force as well. Both keep the first preparation.
The reference tests a prediction of the endpoint.
The simultaneous sample is a separate hypothesis.

**Joint check.** For each of the expanding, steady
and contracting placements, the [ordered replay](impulse_events.json)
recovers 107,520 contacts, 36,288 loop reports and
7,766 sign probabilities through 60 or the active end.
Loads and triggers agree exactly. Meter means agree
with the other solver within \(3\times10^{-7}\),
sign probabilities within \(4\times10^{-9}\).
This comparison includes all triggers in that prefix.
The [earlier travel test](TRAVEL.md) used a different
sign selection. Keep the L1 phase calibration, hand
speed 24/25, unobserved bends and corresponding
frequency multiplier 25/7. The [modular reference](MODULAR_CLOCK.md)
and its conversion remain supplied.

By induction on appointments the three accounts give
the same conditional means and probabilities throughout
the certified lengths in exact arithmetic. The numerical
check stops at 60 for stability. This agreement need not
select any one scale history. In fact use fixed **proper**
slots instead and allow any homogeneous reciprocal scale
factor between 0.845 and 1 in those units. Every optical
interval exceeds or equals 0.845 times its proper
duration. The same speed bounds and bend construction
still work. Without an independent route or optical
calibration, the [gravity comparison](IMPULSE_RADAR.md)
shows how much freedom is left.
