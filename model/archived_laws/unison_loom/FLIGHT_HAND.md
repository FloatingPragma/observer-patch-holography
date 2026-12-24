# What can the hand carried by a transfer tell the observer?

**2a · A sign can report a distant setting while the path stays
fixed.** Receivers 0 and 319 have 714 signs on hands carried
with a single isolated move. Hide three bits in a distributed
opening. Using the hand rate calibrated on the smaller spheres,
the signs favour the recorded word on **three of four** larger
spheres. The fourth gives most weight to a wrong answer.
Only 5 of 4,096 word assignments score at least as well for
this fixed comparison. Hiding just three bits at home 0 without
the extra comparisons gives an inconclusive result.

**2b · What the test establishes.** The receivers compare the same
transactions after delivery. Different settings with identical
loads predict different observations on the carried hand. This
gives a measured response to test in a physical reading. It
supplies no independent range or relative rate of proper clocks.
The [trajectory comparison](FLIGHT.md) excludes treating all these
movements as free flight with resolved fixed bearings.

[Plan and follow-ups](FLIGHT_PLAN.md) · [Sign reader](flight_hand.py)
· [Nominal scores](flight_hand.json) · [Clock check](flight_clock.py)
· [Calibrated scores](flight_clock.json) · [Independent checks](test_flight_hand.py)

## Read a hidden word

Use the [offline replay](FLIGHT.md#replay-the-turn) and select
**Read a hidden word**. Return the slider to zero and reveal
signs. Each step displays the chance of that recorded sign under
each word and the weights from all signs revealed so far. Check the
answer against the opening. Display order is by local label and
address. The weights are normalized likelihoods for the specified
predictor. They require shared settings, transactions and detector
calibration. The final step uses all selected reports on that
settlement, each once.

| L2 history | Signs | Recorded bits | Highest weight | Weight on recorded bits |
|---|---:|---|---|---:|
| 6093 | 177 | 010 | 010 | 41.6% |
| 7093 | 177 | 101 | 101 | 95.4% |
| 8093 | 178 | 011 | 011 | 96.1% |
| 9093 | 182 | 010 | 101 | 17.7% |

## 1 · Keep the actual load paths fixed

Use the same [eight settlements and paired receipts](FLIGHT.md#1--what-the-two-receivers-agree-on).
Take writes 2 through 24 or earlier settlement. For each complete
isolated interval keep a single transfer with any number of holds.
The discrepancy and its hand exchange together. The receiving
home measures the hand at the end of the write. The analyzer gives
one sign. Both outcomes reset the hand.

Take the [opening contrast](FIELD_TAG.md) on each selected seam,
\(z=\sqrt{s}(\mathrm{lo}-\mathrm{hi})/2\). In the ideal law
these are independent standard normal variables. Keep each sign.
The magnitude gives a fair bit by splitting
\(u=2\Phi(|z|)-1\) at one half. Keep the bin of width
\(2^{-32}\) containing the remainder after removing the half.
Magnitudes play no role in the allocation or the stop.
The common electric signal cancels from all later differences.
Thus the load tracks, the mask of sign measurements and the
other contrast settings can be disclosed without revealing
the missing bits in this probability model.

**One home.** Use the three bits in home 0's appointment order.
**Distributed opening.** Also take the least numbered seam at
each of the twelve fivefold corners, skipping duplicates. There
are fifteen selected seams in every history. List bit masks
4, 2, 1, 3, 5, 6, 7 cyclically. For each extra bit disclose
its XOR with the parity of the indicated subset of the first
three bits. The added twelve bits are independent fair bits.
For each choice of the first three there is exactly one possible
setting of the rest for the given parities. All eight words
remain equiprobable. The parities are additional shared information.
This experiment cannot localize the response at home 0.

Measure separation in loop steps. Two seams sharing a corner
loop are one step apart. Use minimum distance from **any** selected
seam. Keep crossings at distance at least two, with starting home
incident to none of the selected seams. The latter check protects
even a hand never reset before the crossing. An earlier exchange
would trigger a reset in its own write. Later direct turns use
disclosed differences. Thus at this crossing a hidden choice can
enter the forecast through the evolving link. The code checks
independence from the choices before the earliest possible arrival,
and at all times if the loop force or the link turn during carriage
is removed.

An additional comparison reads the other hand on the same exchange
when both endpoints have exactly one exchange in the write and
neither touches a selected seam. It returns to the original holder.
This uses a different sign. It need not carry a discrepancy.

## 2a · Prediction and controls

For each possible word take the midpoints of the disclosed bins.
[Reconstruct](reader.py) the link turns from those settings, the
other contrasts and the recorded transfers. The score uses no
hidden matrices, simulation seeds, hand outcomes as settings or
measured loop values. Multiply the predicted probabilities of
the actual hand signs and normalize over eight words within each
history. Sum log weights on the recorded words. Under conditional
independence of the signs from the word, enumerate all \(8^4\)
assignments. Count ties in the upper tail. This is an exact
conditional calculation for the ideal assignment model. A public
pseudorandom seed has no secrecy property.

| L2 comparison | Signs | Gain over uniform, nats | Tail count / 4,096 |
|---|---:|---:|---:|
| Home 0, forward, nominal phase | 912 | −0.104 | 805 |
| Distributed, forward, nominal phase | 714 | 5.624 | 5 |
| Distributed, forward, L1 phase | 714 | 5.620 | 5 |
| Distributed, other hand, nominal phase | 625 | 4.537 | 7 |
| Distributed, both hands, nominal phase | 1,339 | 6.225 | 3 |

At the nominal phase of \(\pi/6\) per write, the distributed forward test omitting 6093
gives 2 of 512 assignments. Requiring distance at least three
gives 6 of 4,096 on L2. The L1 test at distance two has 29 signs
and gives 467 of 4,096. On the main distributed L2 test 459
signs have predicted plus probabilities spanning more than 0.01
across the eight words.

This archive has been used before. The distributed test follows
the weak one-home result. The count 5/4,096 concerns the specified
comparison. For scale, a Bonferroni adjustment over the 18 nominal
full L2 comparisons and the calibrated L2 test gives 0.0232.
Counting the shorter and L1 panels too gives 0.0672. Neither
accounts for all earlier exploration. The result is exploratory.
A fresh test can freeze the distributed choices and the L1 rate.

## Which clock predicts these same 714 signs?

The [finite modular reading](MODULAR_CLOCK.md) on the supplied
five-level reference predicts
\[
 p_i(+)=A_i+\Re(B_i e^{-i m_i\theta}),\qquad
 \Delta u=\theta/\log 3 .
\]
Here \(m_i\) counts active writes since preparation or last reset.
The [amplitude reader](clock_fit.py) calculates \(A_i,B_i\)
independently of the signs. The L1 rate \(0.5253441\) radians
per write is fixed before scoring the L2 signs. Of 714 signs,
221 are positive and 609 have age one.

Use the average probability of the whole sign string over the
eight words at the L1 rate in each history. Multiply over the
four histories to obtain Q. Test alternatives by giving each
history the best of the eight settings or the exact recorded
contrasts, disclosed for the audit. Thus their likelihood
envelope includes the measured settings even with imperfect
midpoint forecasts. Report \(\log Q\) minus the upper log
likelihood for each alternative.

| Alternative with opening allowed to vary | Gain, nats |
|---|---:|
| Erase the interference term | 74.12 |
| Retain interference with zero phase rate | 41.45 |
| Use one common phase at each trigger regardless of age | −3.03 |

The third comparison is inconclusive. With settings disclosed
to both forecasts, the L1 rate gains at least **3.43 nats**
over the best common phase per trigger. That only narrowly
exceeds \(\log 20\) for a single fixed test.

For one common rate, bound every cell of the 7,200-point
phase grid with the [derivative remainder](CLOCK_FIT.md).
Keep cells with upper log likelihood at least
\(\log Q-\log 20\). Conditional on the actual settings the
expected ratio of Q to the true likelihood is at most one
for a fixed design, giving a 95% outer interval on one winding
branch. The conservative interval is 0.2988 to 0.7859 radians
per write, or 0.2720 to 0.7153 modular units. With the settings
disclosed to both forecasts it is 0.4027 to 0.6698 radians.
These intervals concern the stated phase model and instrument.
A change of frequency can mimic a change of elapsed time.
Interference in a calibrated hand does not by itself distinguish
a quantum field from a classical wave model with the same sign law.

## Reproduce

From the repository root run each of `flight`, `bearings`,
`flight_hand` and `flight_clock` as
`python -B -m model.candidate_laws.unison_loom.MODULE`, replacing
`MODULE` by its name. The [tests](test_flight_hand.py) check
the masking independently, follow the hand permutations, enumerate
the assignments and compare both computations of the sign law.
