# Which energy predicts the return of a charge?

**One holder can distinguish the two readings on all 36 catalogue
launches.** Even allowing a separate clock rate for each panel,
the measured duration cost cannot run the charge clock on the
short branch. After fitting the first return, it underestimates
the third by more than .028 in probability for every initial
preparation. This conclusion needs only the two return delays
and the calibration. The two energy estimates also use five
charge frequencies on the same kind of copy.

[Reader](charge_clock.py) · [Binary counts](charge_clock.json) · [Independent replay and interval tests](test_charge_clock.py) · [Commands](README.md#replay)

## Two prices from the same five answers

Use the [catalogue preparations](catalogue.md#sources-and-holders)
and [Bernhard’s charge detector](../../rest_reference/charge_energy.md).
For instance A, H, B are 1442341204, 1442341236 and 1442341207.
Release `20261203-electric-seams-v1`, Level 202 radius 13,952,
seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
All twelve panels use fresh isolated simulations. Each of the
three holders counts continuing records after release, including
waits. Two counts span the ordered visits of one sweep. The
calibration supplies contact rotations, priority, the bounded
[phase lines](../../rest_reference/beat.json) and a separate
[duration detector](../../consensus/lapse.md).

Use the sharp arrangement and each quarter-turn combination with
its cyclic rotation. On every copy first wait the sum of ten
independent uniform draws from zero to seven sweeps. A asks
whether it has the lower, preserving all alternatives within
each answer. On separate copies repeat that question after a
chosen number of counts. Score the following events per attempt.

* First yes, yes then yes at delay seven, and no then yes at
  seven, eight and nine measure the two energies.
* No then yes at five checks the inversion.
* Yes then yes at two and six test the clock directly.

In each neutral exchange parity the three calibrated stationary
lines span the three positions of the lower. Put the normalized
total 1 and the first five frequencies in y. The
[response matrix](../../rest_reference/charge_energy.py) R maps
stationary populations z to y. Use the same estimate R⁻¹y for
both readings. Let K be the six sweep phases within the calibrated
window. Let D be **twice** the six stationary costs per count
inferred by varying visit duration. Subtract the respective
minimum from each vector. Both readings are in radians per sweep.

| Panel 00 | K from charge | D from charge | D − K |
| --- | ---: | ---: | ---: |
| Sharp | 1.591198 | 1.585541 | −.005657 |
| Plus | 1.787511 | 1.733394 | −.054117 |
| Minus | 1.240646 | 1.279367 | +.038721 |

Across all panels the two sign launches give opposite signs of
D − K. **Compute (D − K) R⁻¹y directly.** The same errors enter
both readings. Bounding them separately loses much of the
resolution. The absolute difference exceeds .00129 even on the
least separated trial after the allowances below. The inferred
K intervals overlap the earlier [coherent-port intervals](../../consensus/three_way.md)
on every launch. The unused delay-five frequency misses by less
than .000006. These checks use the same simulator and some of
the same calibrations.

The [catalogue](../../rest_reference/paired_excess.md) now reports
K − D for the sharp launch using a different calibration. We
keep the sign of the original D − K banks here. The
[test](test_charge_clock.py) replaces the phase lines with
[72 stationary charge repeats](../../rest_reference/charge_lift.md)
and applies that comparison to all three launches on each panel.
After reversing the reporting sign the estimates agree to 10⁻¹⁰.
All 36 differences still exclude zero by over .0008 radians per
sweep including the larger repeat errors.

## Could a change of clock rate reconcile the readings?

Allow the proposal that the duration reading generates the clock
with phases λD plus any common offset. Even a different offset
for each neutral parity drops out of this test. Allow a different
scale λ for each panel, shared between its two parities. Take the
short branch where the largest phase spread within each parity is
at most π per sweep. The sign of λ is invisible here, so use λ ≥ 0.

After a first yes, A has the lower. Within each parity that answer
leaves just one ray. Its probabilities q on the three stationary
lines are the first-yes entries of the calibration, since the
projector has rank one there. For phases a the probability of a
second yes after n sweeps is therefore

    F(n,a) = Σ qᵢ² + 2 Σ_{i<j} qᵢqⱼ cos(n(aⱼ−aᵢ)).

Neither question mixes the two parities. Arbitrary initial
correlations, including coherence between parities, give a convex
combination of these two answers. Use both extrema independently
at each delay. The first-yes probability exceeds .08 on every
normalized preparation after the blind wait, using the smallest
calibrated q and the residual bound below.

1. For K the first return lies between .2500 and .2505 on every
   panel. For λD this return decreases strictly up to the stated
   phase spread, since all the cosine arguments are then in [0,π]
   and the q are positive. At 1.055 it exceeds .256 in both
   parities. At 1.09 it is below .244 in both. This brackets
   every possible match, including the sampling errors.
2. On each panel bound F(3,λD) over **all** of [1.055,1.09] by
   interval arithmetic on 35 closed subintervals of width .001.
   Even its larger parity result falls more than .028 below the
   smaller F(3,K). The intervals include errors on q, K and D.
   The [tests](test_charge_clock.py) verify the binomial records
   against both K predictions and repeat the trial with half the
   exchange rate. The changed law retains all writes and visits.
   Its first return exceeds .72 in both parities.

The two delays were chosen after exploring predictions. They
are distinct from the five charge frequencies used to infer
prices. This test extends the [coherently timed comparison](../../rest_reference/transition_clock.md)
to unknown launches with a rate fitted on the first return.
It does not cover arbitrary windings or independent rates for
different stationary lines.

## Resolution and scope

The simulated banks draw binomial counts for 2³⁶ copies per event.
A union bound on 288 two-sided Hoeffding tails gives absolute
error η = .00001 simultaneously at 99% coverage, including 10⁻⁹
for numerical evaluation. For joint yes frequency j and first-yes
frequency p the observed ratio differs from the true conditional
return by at most 2η divided by the observed p. All 36 first-yes
fractions exceed .26, so the error is below .00008. Every miss
remains in the stored bank.

Use the [charge error calculation](../../rest_reference/charge_energy.md#why-five-frequencies-suffice).
The wait costs at most 2(.17¹⁰ + 10⁻¹⁰) per frequency. Allow η
for each calibrated response entry and η for sampling. Multiply
their combined bound by the sum of absolute coefficients on the
five frequencies in the corresponding row of K R⁻¹, D R⁻¹ or
(D − K) R⁻¹. Allow 10⁻¹⁰ per phase line and four times the
per-count duration radius for D and D − K. This covers both the
mean and its subtracted minimum because the true populations are
nonnegative and normalized. A 10⁻⁹ pad covers phase and rounding.
The resulting radii are below .00481, .00494 and .000477 respectively.
The charge and duration sampling budgets together give at least
98% simultaneous coverage under the stated calibrations.

Every arm carries one lower and one upper. Adding a common energy
per stock changes neither return nor either excess. The inference
distinguishes two proposed energies of the whole launch. It leaves
the identity and absolute rest energy of a localized charge open.
