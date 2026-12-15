# Can another observer find both charges by measuring work?

**Each of three remote receivers can distinguish the four
placements on the same pair of contacts.** An observer
can estimate how often both charges reach their tips and
predict the response at a different phase on a third link.
At fixed static prices the correlation changes when
the contacts share oscillators. The effect reverses
when the exchange rate is halved.

These are results of a calculation on a separate apparatus.
The simulated counts below illustrate the precision required.
The most expensive test needs almost nine trillion successful
preparations per bank. No such Collider run was performed.

[Question](PLAN.md) · [Local probe](PROBE.md) ·
[Error bounds](LINE.md) · [Pulse prediction](SLOPE.md) ·
[Replay](readout.py) · [Tests](test_remote.py)

## What is prepared?

Use the [paid pair](../joint_price/README.md) on the Level 4
chart of `20261203-electric-seams-v1`, seed 2026120113,
manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The lower charge starts at 1207 and the dual at 1197,
with charges −3 and +3 in thirds. Their respective tips
are 1204 and 1189. The connector runs through 1205 and
1194. The calibrated active line uses the proposed
continuous action and its [work switch](../joint_price/SUPPLY.md).
Each observer counts all continuing visits on their own
matched clock, starting at release. The common unit, phase
settings, switch and coherent probe are supplied.

For calibration hold both charges. On repeated copies
each observer measures the extra debit for a second
signed pair across its own link, in both orientations.
Their difference gives the following local electric
readings. A 1 means the corresponding charge is at
its tip. Values here are rounded.

| Oriented aperture | 00 | 01 | 10 | 11 |
| --- | ---: | ---: | ---: | ---: |
| 1192–1236 | −.104109 | −.176235 | −.228772 | −.300899 |
| 1210–1211 | .091090 | .217960 | .135501 | .262371 |
| 1194–1205 | 1.044590 | .674935 | .687440 | .317785 |

On independent test copies stop the motion and make
three [local comparisons](PROBE.md) over 147,423 visits.
Only that receiver's three answers enter its position
record. The third aperture is reserved for comparison.
The two calibration charges may be placed on the connector
because the connector carries flux without occupying
either intermediate holder.

The four-way restriction matters. Place another held pair
on a bridge outside these links and the charged contacts.
Its entire field is on that bridge. It adds 1/12 to the
price and leaves the three voltages unchanged. The
[extra source test](test_remote.py) checks this ambiguity.
An independent total debit can reveal it. Local agreement
alone cannot identify all the sources on the screen.

## Can one observer predict what another will record?

Enable just one charged contact on the lowest paid line.
Apply the [root phase](../carrier_test/REST.md) with
either sign, wait one count and stop. Subtract the tip
frequency for the positive phase from the negative one.
Each of the first two receivers uses φ = π/32. The third
uses 3φ. The tip amplitude has the form A + exp(iφ)B,
so the difference scales exactly by 3−4 sin²φ. A fixed
sampler of the undriven positions would give zero.

At g = π/4 on the lower contact the first two receivers
predict intervals .2575–.3077 and .2670–.3173 at the
third aperture. Its own simulated sample gives
.2801–.2971. Both forecasts also overlap the third
interval with the dual mobile and in both half-rate
tests. Each sign uses 2¹⁸ accepted copies per bank.
This checks phase-sensitive motion under the assumed
phase control. An apparatus that changes its classical
sampling law with the setting could imitate this statistic.

## Which part of the price changes?

Enable both contacts. Compare the shared field with a
control giving each exchange its own transverse modes.
Hold the four longitudinal prices fixed. Each receiver
estimates the covariance of the two tip bits from its
own four counts. A negative value means fewer joint
tips than a product of the measured marginals predicts.

| Exchange | Shared covariance × 10⁶ | Separate covariance × 10⁶ | Copies per bank |
| --- | ---: | ---: | ---: |
| π/4 | −41.510 to −41.498 | −57.501 to −57.493 | 2³⁶ |
| π/8 | −117.798 to −117.610 | −115.524 to −115.405 | 2⁴³ |

These intervals bound the line calculation. The separate
[finite samples](LINE.md) resolve the ordering at each
aperture in the replay. A [free pulse](SLOPE.md) predicts
the reversal and the sign at a third rate. Its leading
approximation misses the magnitude at all three rates.

For g = π/4 on the shared field the total price includes
.12764192 in mean static energy, .00975041 in exchange
and .00636324–.00636338 in oscillator energy. Units are
radians per matched count. Turning off exchange returns
its contribution on average for the ideal sudden switch.
Combining the simulated remote counts, exchange records
and debit bins puts the oscillator part inside
.006337–.006391 at each aperture. The half-rate result
is .003568–.003572. These prices exclude resetting the
apparatus. Equal and opposite constant offsets on the two
charges leave all pair prices unchanged. The comparisons
supply neither an individual free rest energy nor a
spatial spin or exchange identification.

## Reproduce

From the repository root in a POSIX shell run

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.remote
python -B -m "$m.readout"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m"
```
