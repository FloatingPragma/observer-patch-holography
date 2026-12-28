# Two payers tell observer 45 when to answer

Observer 45 can recognize the source event **while its own clock is advancing**. On bounded Level 202 opening 1500 it asks who paid it at credits 1933 and 1935. If the answer is 26 on both pages, it reports yes. This occurred on source placement 11 alone. On all eight placements 26, 66 and 68 received the answer on subsequent ordinary payments. The original source reporter was disabled. No outside clock or announcement that the experiment had ended entered the decision. The apparatus preparing the new probe still funds it after the original clearance. [Frozen decision and enrollment](PLAN.md) · [New paid receipts](decisions.json)

## 2a and 2b · Which observer can know, and when?

The experimenter reuses the four-grant source menu and a probe supplying eleven units at 26 and ten at 144. Only the earlier tagged experiment, conducted on the same eight source settings, supplied a label on the original 26→45 ticket. The probe funding and detector on this opening were selected using calibration data. We replayed eight new prepared histories with a yes/no reporter and another eight reversing the reporting codes. At every active home the full post-probe sequence of payment doors agreed with the earlier unlabelled histories. Each outgoing answer matches its recipient's local book by sender, door, ordinal and payload. [Source tag and probe selection](../material_probe/README.md) · [Native decision experiment](acquire_decision.py)

Up to and including its 23rd fresh receipt, 45's entire unlabelled probe record on placement 11 is also possible on placements 2, 3 and 10. On the 24th fresh receipt, the payer sequence distinguishes 11. All eight preparations reach that credit. The two payer entries needed are receipts 22 and 24, or 21 and 24. A single payer observation suffices one tick later, when only 11 receives from 68. Issue-side sequences alone never identify 11 at any receipt deadline reached in all eight trials. These results cover the fixed opening and detector. On a held opening, 1501, placements 10 and 11 give identical entire unlabelled probe books at 45. [Exhaustive local prefix comparison](read.py)

## Two clocks time the same payments

Follow the seventh, eighth and ninth fresh payments on one door from 45 to 66. On opening 1500 they are ordinals 645, 646 and 647. Each issue has a matched receipt. These three signals allow each observer to measure two intervals on its own clock.

| Source preparation | 45's two send intervals | 66's two arrival intervals |
|---|---|---|
| Opening 1500, placement 11 | 3, 3 | 3, 1 |
| Opening 1500, other seven placements | 3, 3 | 3, 3 |
| Held opening 1501, all eight placements, same relative tickets | 3, 3 | 3, 3 |

The double ratio of the second interval to the first, evaluated at each end, cancels any fixed affine recalibration of either clock. On placement 11 it is 1/3. At the eighth issue 45 reads 1933 and 66 receives at 1964. At the ninth issue 45 reads 1936 and 66 receives at 1965 on placement 11 or 1967 on the other seven. The unlabelled, truthful and reporter-disabled experiments give the same dates. The first interval elsewhere in every train also arrives one credit apart. On placement 11 the nine equal send intervals produce arrival gaps of 1, 2, 2, 3, 4, 3, 3, 1 and 3. Thus the local shortening identifies this particular source event at a specified pair of tickets. [Matched pulse trains and controls](pulse-intervals.json) · [Independent bilateral decoder](pulse_intervals.py)

## How much timing uncertainty could explain the train?

Suppose the two clocks have independent origins and a constant relative rate r. Allow each dated event to occur anywhere in a window of width w times its own clock's tick, and let g be the spread of transfer delays in receiver credits. For a pair, the difference of receiver dates minus r times the difference of sender dates has magnitude at most (1+r)w+g. This only uses the two local books, the ordered tickets and the stated timing interpretation.

Because ranks 1, 4 and 8 have successive intervals 9 and 12 at 45, and 5 and 13 at 66, both 9r−5 and 13−12r must lie below that tolerance. For constant delay (g=0) this forces **w ≥ 19/13**. Even allowing a whole tick at *each* clock, the delay must vary by **at least 6/7 of a receiver credit** if the clock rates are constant. Both bounds are attained on all ten matched tickets at r=6/7, as an exact rational construction verifies. A perfectly stationary signal delay and constant clock ratio cannot fit this source train with one-tick date windows. Physics interpretations still include variable signal handling, variable clock rates and combinations. For a gravitational prediction the same source needs an independent energy and area calibration and a light or free-motion readout. [Finite clock proof](ClockTrain.lean) · [Attaining assignments](read.py)

Run `python3 -I -S -B pulse_intervals.py` and `python3 -I -S -B read.py` to check the archives. Run `python3 -I -B acquire_decision.py` for the sixteen native interventions. From the repository's Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/entropy_volume/clock_decision/ClockTrain.lean`.
