# A free probe moves farther from observer 5, then returns

One unit released at observer 18 took its first two free steps through 35 and back to 18 after the away treatment. Observers bought a ruler during that passage. At all three bids the probe first moved farther from 5 in work range, then closer. After the toward treatment, it travelled through 7 to 0, moving closer to 5 on both legs. All 84 bid continuations reproduced the [advance forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/8bd4abe137) in both service orders. [Signed journals](books.json.gz)

| Ruler bid | Away, 18→35→18 | Toward, 18→7→0 | Toward second leg faster inward if t₂/t₁ is below |
|---:|---|---|---:|
| 6 | √(20/18) → √(24/18) → √(20/18) | √(21/18) → √(18/18) → √(11/18) | 2.72410 |
| 12 | √(42/36) → √(48/36) → √(42/36) | √(44/36) → √(35/36) → √(22/36) | 1.70903 |
| 24 | √(87/72) → √(100/72) → √(87/72) | √(89/72) → √(69/72) → √(47/72) | 1.28705 |

Observers priced each range from the extra issues an endpoint buys at itself and at the other endpoint. They subtracted the remaining receipts of an unperturbed free release. Purchases made on admission, after either arrival, and after clearance bought exactly the same extra directed tickets. The order of recorded events distinguished an in-flight purchase from letting the flight finish first in 54 of the 63 pre-clearance purchases. In all six first-leg comparisons, using the [prior ruler before the release](../README.md) would have given a different magnitude.

**What observer 18 can time.** On the away arm 18's journal records one issue followed by one receipt. Observer 35 records the matching receipt and reply. One receive credit elapsed on 18's own counter. The change from outward to inward radial speed holds for every choice of positive leg durations. If 18 interpolates the intermediate reading with positive durations summing to its one credit, the centred radial rate of change of velocity is −2Δr/(t₁t₂) ≤ −8Δr per credit², where Δr is the first range increase. The three upper bounds are approximately −0.805, −0.597 and −0.634 work-range units per credit². They follow from t₁t₂ ≤ 1/4. The interpolation does not measure either one-way duration. On the toward arm the two ends are different observers, and changing the duration ratio can reverse the sign in the last column.

This gives a change in radial motion for a freely released signal in measured work coordinates. Extracting gravitational acceleration requires a physical ruler and clock, a freely falling body identified independently of the signal, and a mass–response law that predicts its readings. The observer data here establish the free route and the work-range reversal on one bounded preparation.

Run `python3 -IBS read.py` for the archive replay. With native dependencies available, `python -IB acquire.py` repeats both treatments, four cuts and both service orders.
