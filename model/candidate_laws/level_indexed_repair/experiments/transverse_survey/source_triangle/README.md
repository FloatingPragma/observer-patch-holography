# Two ways to hear back from the same observer

On all sixteen source preparations, observer 43 hears back from 95 **five of its own credits later** when the round trip avoids 66. Both routes really pay every relay in both directions. On the first bounded Level 202 opening the two returns take seven and two credits. On the held opening they take eight and three. A credit is one receipt in 43's own journal. [Enrolled routes and controls](PLAN.md) · [Native endpoint books](surveys.json.gz)

Observer 95 can also send two replies at the same local credit in one
continuation. Their order and separation are then dated in one book at
43. [Paired returns with a controlled wait](paired_returns/README.md)

## 2a · Follow one reply

Start at the eighth 45→66 probe ticket on each of the eight four-grant placements at openings 1500 and 1501. Observer 66 marks the start on a paid message to the caller. Each relay waits for a marked payment from its appointed predecessor. The far observer marks the return separately. For each claimed hop the reader pairs both ends by sender, door, absolute ordinal and payload. It checks that the payer had already received the preceding ticket in its own book. All five funded routes close on every placement, and the far responder always issues its reply before its next receipt. [Bilateral decoder](read.py) · [Hop-by-hop dates](readings.json.gz)

| Funded outward path, retraced on return | 1500, placement 11 | 1501, every placement |
|---|---:|---:|
| 43 → 66 | 1 at 43 | 1 at 43 |
| 95 → 66 | 2 at 95 | 2 at 95 |
| 43 → 64 → 93 → 126 → 95 | 7 at 43 | 8 at 43 |
| 95 → 126 → 93 → 64 → 43 | 8 at 95 | 7 at 95 |
| 43 → 66 → 95 | 2 at 43 | 3 at 43 |

The two 43→95 spans in the table hold on every placement of their respective openings. On 1500, placements 3, 7, 10 and 15 give exactly the same five funded spans as 11. On placement 11 the return mark from 95 first reaches 43 through 66 after six credits. The enrolled return from 64 reaches it a credit later. This distinction matters when a messenger can make copies.

The apparatus supplies three extra units at each activated caller and relay. In the control it changes only the far observer's grant from three to zero. Across 80 such controls, 61 enrolled returns close. In 19 the first reply mark from the appointed neighbour belongs to an earlier ticket than that neighbour's certified forward payment. For example, on 1500/11, 95 accepts ticket 668 from 126 at credit 1987. Ticket 669 carrying the enrolled return arrives at credit 1988. A reader accepting the first mark would assign a different history to the reply. [Native continuation](measure.py)

## 2b · Which triangles fit these clocks?

Treat the four-edge bypass provisionally as a measurement of transverse separation. Normalize one credit at 43 to one unit. Using the two reciprocal raw bypass spans to calibrate 95 gives side readings of 1, 7/4 and 7 on 1500/11. Those numbers violate the triangle inequality. The same raw identification fails on all sixteen preparations. A signal travelling by an appointed relay can take a detour, and the relay can receive other payments before issuing the signal.

Now give **each of the six clocks its own positive duration**. From each caller span subtract every intermediate relay and far-end wait at the scale of the observer who recorded it. Ask whether the remaining travel term stays the same when remote funding changes, agrees in reciprocal bypasses and composes through the two separately measured radial paths.

* **Seven placements rule this out from the echo books alone.** On held 1501/2, both transverse returns take eight credits at 43. Observer 95 replies on its receipt credit in both. Every recorded wait agrees except at return relay 64, which waits one additional credit in the funded arm. Exact stationarity would give that extra credit zero duration. The same contradiction occurs on 1501/3, 10 and 11. On 1500/2, 6 and 14, the central route and its two radial controls likewise force a positive clock term to vanish.
* **Nine placements admit every transverse side between 0 and 2 when both radial sides are 1.** For any such side L, the clock scales in observer order (43, 95, 66, 64, 93, 126) can be (1, ½, 1, 4−L, 3/2, 3/2) at 1500/3, 7, 10, 11, 15, or (1, ½, ½, 7/2−L, 1, 9/2) at 1501/6, 7, 14, 15. Substitution gives the same residual on every certified dose of each path. These are positive choices throughout the interval. Placing the transverse endpoints at (−L/2, 0) and (L/2, 0), and the centre at (0, √(1−L²/4)), realizes every included angle strictly between 0 and π. This construction covers the survey's corrected echo spans. [Exact coefficient checks](calibrate.py)

**An independent calibration changes that conclusion.** Direct signals from 43 and 95 had already arrived at 66 before the survey began. If the clock scales also account for that train with stationary direct delivery, the three funded radial/central exchanges fail exact composition on **all sixteen** preparations, even allowing one-credit windows at emission and reception on the calibration train. The comparison tests transfer of clock rates, stationary handling and the identification of corrected relay spans with travel. A common proper area or gravitational focusing still needs an independent physical calibration. [Matched pre-survey train and error bounds](train_calibration/README.md)

Run `python3 -I -S -B read.py` and `python3 -I -S -B calibrate.py` here for the ticket and calibration checks. Run `python3 -I -B measure.py` to repeat all 160 native continuations.
