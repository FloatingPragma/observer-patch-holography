# Can three returning marks define a material phase? · OW-03 and OW-30

**S issued on the same three doors in the same order on two free flights. Delaying the second release put its first and last issues later than the first flight’s, while its middle issue came earlier.** This ordering survives every common increasing graduation of the pilot clock. With a *uniformly* graduated pilot, even allowing unobserved complete phase turns limits a common period on the enrolled flights to **strictly less than 2½ ticks**. Phases arbitrarily close to that limit can fit. The records bound a proposed frequency. An independent energy-to-frequency calibration and identification of a matter mode remain open. [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=three-timed-departures) · [Prior independent motor](../README.md)

## S reads the clock and buys back the same return (1, 2a, 2b)

On the bounded Level 202 ring S is 32670721 and its motor H is 32670726. On the complete Level 1 mounting the roles are 0 and 17. The motor starts with one resident and receives 45 pilot units upfront. Each turn sends three payments on the native doors. S counts its own H receipts. The apparatus retires each of the three delivered pilot units after its recipient signs. S receives one science grant after the chosen pilot receipt. Ordinary repair then carries that single surplus. Inspect S’s first three science issues on the registered sides. Each lies strictly between its reported pilot receipt and the next one. The old 770 far-catcher openings supplied the routes before the new clocked acquisitions. [Registered predictions](PLAN.md) · [New native books](books.json.gz)

| Opening and launch | Pilot receipts before S’s first, second and third issues |
|---|---|
| 85, release after pilot 1 | 1, 6, 9 |
| 161, release after pilot 2 | 2, 5, 11 |
| 85, release after pilot 2 | 2, 7, 10 |

In every selected flight S’s third issue paid H on H’s first receipt. From that instant keep the returned surplus, or withdraw one at H after the signed payment. H completes all fifteen pilot turns on either arm. S then asks whether it receives the next H job with zero or one new grant. Keeping the return saved exactly one grant; the clock-only blank and the withdrawal both required one. H’s ready side for that job was fixed independently of the ring opening. This measures work on the flight whose dates S read. The two mountings, reversed source intake, blank and paired withdrawals gave 172 native exposures. [Acquisition](acquire.py) · [Independent ticket and clock reader](read.py)

## What a change of clock can explain

Of the 770 archived launches, 96 produced three source issues. Compare ordered pairs that have the same initial paying side and hence the same three outgoing sides. Exactly 44 choices of two launches and a positive integer delay let the second start and finish later yet cross the middle mark earlier, with the clock bins disjoint at each comparison. All 44 predictions held at both intake settings on both mountings. Within a run the three issues are on S’s own journal. Comparing runs assumes the same calibration of S’s motor receipts. Every sub-tick position consistent with the journal is allowed.

If these issues register three *unwrapped* phases in the same sequence on both flights, a constant positive phase rate within each flight puts the middle time at the same fraction λ of the way from the first to the third, where 0 < λ < 1. The rates themselves may differ. Both endpoints are later for the second flight, so every such weighted average is later. S records the middle issue earlier. Changing all the clock tick spacings together preserves the contradiction. Delaying another copy of 85 is a positive control: a uniform tick calendar with all issues halfway into their bins fits that pair at λ = 5/8.

## How fast could a clock with hidden turns be?

Now allow any number of undetected full turns, three unknown fixed door phases, an unknown starting phase per run, and any event positions within uniformly spaced pilot bins. Test one *common* period P. This is a weaker phase-registration condition and a stronger clock calibration. For openings 85, 161 and 184 the observed numbers of ticks between the first two issues are respectively 5, 3 and 2; between the next two they are 3, 6 and 5. Each actual gap is within one tick of that count.

Suppose P ≥ 2½. The first gap on 85 exceeds each of the other two by a positive amount below five ticks. With the same two door phases, either difference must be a whole number of periods. Both would therefore be one period. The first gaps on 161 and 184 would be equal. Their total spans lie strictly inside (8,10) and (6,8) ticks, so 161’s second gap exceeds 184’s. Opening 184’s second gap in (4,6) also exceeds 85’s in (2,4). Thus 161’s second gap exceeds 85’s by at least two periods. Their difference is strictly below five ticks, a contradiction.

The upper bound is sharp even including the fourth observed gap pair (7,3). Take P = 5/2 − ε for 0 < ε < 1/8. Let the two forward arcs between successive door phases last 1/4 and 2 + ε ticks. Add the indicated whole periods to each arc.

| Observed first / second gap | Extra whole turns on first / second arc |
|---|---|
| 5 / 3 | 2 / 0 |
| 7 / 3 | 3 / 0 |
| 3 / 6 | 1 / 2 |
| 2 / 5 | 1 / 1 |

For every row both arc durations and their sum are inside the observed open gap intervals. This is sufficient: each of the three measured bins defines an open interval of possible launch times after subtracting the predicted elapsed duration; the three intervals overlap pairwise and therefore have a common point. An undetected rapid clock is consequently compatible with all these records. Route-dependent phase pickup, a different marker on the material excitation, and unequal tick durations remain alternatives. H’s terminal work measurement supplies no value for Planck’s constant and these runs measure no wavelength. [Exact arithmetic](period.py) · [Required free-mode and energy comparison](../../../../../../../openwave/PHASE.md)

Run `python3 -IBS read.py` to check the archives, period bound and attaining family. Run `python3 -IB acquire.py` in the native NumPy environment to reproduce the books.
