# A returned pilot calibrates the same door used during the free flight

On both collar widths, a paid return at O's **22nd** timing mark reproduced a prediction from its 14th. Y's return arrived before O issued its next payment. Withdrawing the pilot at Y while paying the same extra grants erased the return. All five motors were operating during both tests. This bounds the earlier near-fork flight on an explicitly graduated clock: **the occupied-to-vacant angular timing ratio is at most 2.7**. The [spatial test](../../../central_direction/README.md) needs a value above 687.50888. A clock that repeats the measured pattern but permits unequal intervals inside it still admits 1,024. [Advance forecast](PLAN.md) · [Complete continuously powered books](meter.json.gz) · [Exact reader](read.py)

## The two measurements at O

Retain the two earlier jobs at the fork, both C holdings, the ring and its bypass. The other four motors now take 27 complete turns. At the near vacant landing O an incoming payment from K (…788063) authorizes the next funding in a repeating series of two, three and three grants. O's own books show the two, three, three issues on **all nine** repetitions. The apparatus releases the science payment at 15 on P's third original receipt. Every ordinary science payment's payer, payee and payload and the opening and closing B/C bid receipts reproduce the [five-motor comparison](../README.md) on both collars. The probe reaches the same landing on each preparation. Timing payments are absorbed there. The working stocks of the motors are restored.

- **During science.** On the vacant ring Y receives science, then receives O's seventh pilot, then issues science to O. Between issuing that pilot and detecting science O issues two more payments. The science signal left 15 independently of the pilot.
- **After science.** Allow Y to spend a selected incoming O pilot. The small additional budget lets Y reach its O outlet on its final payment. A matched exposure withdraws that pilot as usual and admits the identical budget: Y reaches the preceding outlet and O receives no return. Each selected pilot has a separate preparation. O's funding at every K receipt stays the same. The other four motors and both sets of receiver journals continue through the comparison.

| O→Y pilot retained after science | 14 | 15 | 16 | 17 | 18 | 22, held |
|---|---:|---:|---:|---:|---:|---:|
| Further O issues before the paid return on the vacant ring | 0 | 2 | 2 | 1 | 1 | 0 |
| O receives this return when the pilot is withdrawn | No | No | No | No | No | No |

In nine K periods O pays 24 issues and cycles through its three outlets eight times. Repeating the 14th-mark comparison eight O→Y marks later correctly forecast the 22nd-mark count, including the corresponding occupied and bypass controls. Both widths give the same results. The detector is an experiment installed in the repair process. Its funding and its response at Y after the original detection are supplied.

## What clock calibration the implication uses

Take one complete turn of each original motor as the time unit. Date only one designated outlet per turn on those four motor journals. Their receiver clocks mark the arrivals from each designated payer. The two original receiver streams at P and Y retain their phase across the four preparations. O completes eight issues per three units of its local K receipt clock. Uniformly graduate consecutive O issues at 3/8 unit and the consecutive O→Y receipts in Y's journal at 9/8. The two clocks have independent origins on each preparation. The same clock phases work across all six return choices and withheld controls. The reader assigns strictly ordered dates to **every** payment, including every job at the four other motors. Assigning each of their individual jobs a date exactly one third of a unit apart adds a constraint that fails on these records.

Write *aᵢ* for the transit of O's *i*th pilot to Y. Between marks 7 and 14, the two graduated clocks each advance seven times 9/8. Between marks 7 and 22, both advance fifteen times 9/8. Therefore the unknown clock origins cancel and *a₇ = a₁₄ = a₂₂*. The short return gives *a₁₄ < 3/8*. The O bracket at science lasted more than 6/8. Its part after Y receives pilot 7 is inside the actual vacant outgoing science interval. Thus that interval exceeds 3/8 on this calibration. All these comparisons use events dated by O and Y themselves.

The full paid order gives stronger limits on either the 14th or the reserved 22nd run. Let *s* and *t* be the total P-to-detection durations on the vacant and occupied rings, and *v₀* and *v₁* their Y-to-detection durations. The exact propagated inequalities give *v₀ ≥ 5/8*, *v₁ ≤ 9/8*, and *t ≤ s+3/8*. Using *v₁ ≤ t* and *s ≥ v₀* in the [ratio envelope](../read.py) yields **v₁t/(v₀s) ≤ 27/10**. This is the two-job timing test of the registered angular construction. A physical 3D survey of the metered preparation and the identification of this paid response with gravitation are further premises.

## How much clock error matters?

The paid eight-issue repeat and the observed 22nd return survive a weaker timing description. Give each of the eight positions on O's three-unit cycle a free phase, and each of the eight O→Y receipt positions on Y's nine-unit cycle a free phase. Keep the independent original receiver clocks and require the same repeated profiles on every held exposure for each preparation. On both widths, exact strictly ordered dates for **all six returns and their controls** then admit angular timing ratios 1 and 1,024. This directly isolates the remaining physical subperiod calibration.

For the weaker clock description the records still give *v₁ ≤ 2* and *t ≤ s+1*. An independent bound *v₀ ≥ x*, for *0 < x ≤ 1*, gives a ratio at most *(1+1/x)²*. The exact sufficient threshold for an upper bound below the required ratio *Q* is therefore *x > 1/(√Q−1)*. A bound of 1/25 unit already gives 676.

In measurable terms let *b* be O's elapsed time for the two issues following pilot 7 during science, *g* the O issue interval that encloses the 14th or 22nd return, and *d* the elapsed O-issuer time minus elapsed Y-receiver time between the science and held pilots. The signed contacts imply *v₀ > b − g − d*. That inequality needs no equality of the two one-way transits. Any joint calibration with *b − g − d ≥ 1/25* suffices. At the nominal *b = 3/4*, *g = 3/8*, a positive mismatch *d ≤ 67/200* unit still suffices. The largest mismatch justified by the conservative ratio envelope has boundary *3/8 − 1/(√Q−1)*. An error in either local issue span enters this same budget. The paid counts establish the cycle averages and held count. They leave this finer elapsed-time bound to a physical clock calibration.

## Why the first calibration was replaced

The earlier control powered O at full capacity, then split its batch exactly at the calibration pilot and refilled before the next eligible service. The mark-22 bracket fits the original fine clock graduations with the other motors stopped after turn 19. Keeping F→Y live also fits. Keeping K→O live contradicts those same fine graduations in the vacant ring, even when the calibration return is withheld. An earlier split at mark 19 with the original motors active fails too. The continuous two, three, three funding sequence above allows both K and F to stay active through the held test. [Split-batch records](books.json.gz) · [Calibration checks](split_read.py)

Y can also date the distant events by earlier and later tickets on [its own unwrapped credit clock](../observer_clock/README.md). That comparison gives a sharp whole-tick ceiling of 16/3 at the original launch.

Run `python3 -IBS read.py` and `python3 -IBS split_read.py` for the signed-record checks. Use `python3 -IB acquire.py` in the simulator environment to reproduce both archives.
