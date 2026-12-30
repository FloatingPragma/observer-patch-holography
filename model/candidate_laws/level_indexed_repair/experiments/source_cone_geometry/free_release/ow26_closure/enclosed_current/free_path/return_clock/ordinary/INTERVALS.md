# How long was the return to observer 2?

**Two clocks on the same flight narrow the interval.** On 317 preparations a fast payment through 1 counted one more mark than a fast payment through 11 on the matched copy. The difference follows from where the return from 9 falls in the receiving order. If both fast trains have the same uniform period and swapping the instruments preserves the trip duration, a reading of 39 at 1 and 38 at 11 puts the trip strictly between 38 and 39 fast periods. The data still admit very different divisions between travel and waiting.

This tests level-indexed repair v0.1 on the bounded Level 202 patch, opening 2026. The final law remains open. See the [preparation and predictions](PAIRED.md), the [earlier one-clock test](README.md) and the [first originals in a separate experiment](../../../../../../../outer_binding/guide_modes/opposite_attachment/last_job/carried_page/README.md).

## 2a · Read the two clocks on one book

The paid devices use separate doors. At observer 2 the order is 1, 9, 11. One device issues directly. The second receives a payment from its own feeder and passes one in three through the door to 2. Observer 2 launches after eleven direct receipts. We repeat on a fresh copy with the two roles interchanged. Both devices use the same repair service. The funding, collection of deposits and launch trigger are supplied.

For each of 135 single purchases and 182 ordered pairs, the free release identifies the route by matching both copies of every payment. From launch to first return it took 2d transfers, with 27 distinct values of d between 1 and 43. The fast clock through 1 gave d and the fast clock through 11 gave d − 1. The first slow mark before launch set the phase. The [reader](read_pair.py) correctly predicted every later slow mark through the return in all 634 live exposures. Once the device payments are separated, every ordinary message matches the free release through the next issue to 11. That issue can change the subsequent clock. The reader stops using the clock before the issue.

### Period ratio from the clock controls

In the controls without a launch, 2 reads 90 fast marks and 30 slow ones. Suppose fast marks have dates 0 through 89 in fast periods, and slow mark i has date a + iQ. If k fast marks precede it, the date is strictly between k − 1 and k. Drop the lower limit for k = 0 or the upper for k = 90. A common a exists exactly when every lower limit on a lies below every upper limit. Comparing every such pair gives the following exact bounds.

| Controls | Lower limit on Q | Upper limit on Q |
| ---: | ---: | ---: |
| 480 | 86/29 | 88/29 |
| 154 | 86/29 | 85/28 |

With a common rate ratio and a free phase per control the intersection is **86/29 < Q < 88/29**. Both trains are assumed uniform here. The control orders alone give this interval without assuming equal trip durations.

### What two instruments can establish

Now use the live records. Suppose fast periods agree across the swap, both trains are uniform and the same return takes the same duration D on both copies. Use strict dates at 2 in fast periods. The d marks from 1 require D > d − 1. On the other copy 11 pays just before launch and again immediately after the return, with d − 1 intervening marks. Hence D < d. This uses the payment immediately after the return and before the next issue, including when d = 1.

The interval **d − 1 < D < d** is sharp for these launcher records, even with exact 3-to-1 gears. Write D = d − e, with 0 < e < 1 on each trial. Choose a common launch offset L between the largest e and 1, and a common offset B between L minus the smallest e and L. In group k put the receipt from 1 at k and the receipt from 11 at k + B, retaining only every third receipt of whichever train is slow at its observed phase. Launch at 11 + L. The return at 11 + d + L − e falls strictly between the two possible receipts of group 11 + d. These dates preserve the measured order on both copies for the whole panel.

### Can a common travel time remove the ambiguity?

Give every transfer of the ordinary flight a common positive duration T and every intervening relay a common positive wait H. These additional hypotheses predict

    W = 2(T + H)
    D = 2d T + (2d − 1) H = d W − H.

The data then require 0 < H < W/2 and 0 < H − d(W − 1) < 1. For W at most one, the second condition tightens the upper bound on H to at most 1 + 43(W − 1), which must be positive. For W above one it requires H > 43(W − 1) and H < W. Intersecting with 0 < H < W/2 gives exactly **42/43 < W < 86/85**. Every interior W admits a wait in the resulting interval, and the construction above gives the local dates.

Even taking W = 1 leaves every wait between 0 and 1/2 possible. For the longest and shortest returns the duration ratio equals (43 − H/W)/(1 − H/W). It can take **every value strictly between 43 and 85** under these travel and wait assumptions. Without the assumptions the ratio has no finite upper limit. The [exact check](dates.py) verifies the endpoints, interior examples and entry order. This calculation covers the clock records at 2 and the ordinary path lengths. It makes no uniform travel or handling assumption for the supporting apparatus. A separate measurement of the delay between receiving and paying at a relay would test the ambiguity. These counts do not establish proper time or a mass.

## 2b · Who can tell the routes apart?

We also replaced the [triggered reports](README.md) with five fixed labels placed after the source clears. When a home first reaches exactly two labels it seals its own address and local receipt number. The ordinary payments carry these pages. Take 2's count, combined label set and first pages at return. Their content agreed across the free and both clocked exposures. The combined mask alone was 31 throughout.

On the 135 single purchases, 30 such keys identify 26 paths. Apply this lookup to two purchases in increasing order. Of 91 answers, 28 are right, 61 unlisted and **two wrong**. Buying first at 114 and then at either 135 or 170 imitates buying only at 77. All three give 39 corrected marks and page 10 written at 71 on receipt 17. The two imitations follow the same different route.

Observer 83 can help. Its first payer after the source clears was 110 for 77 alone and 114 for the imitations. Across the 226 singles and increasing pairs, adding just this first payer gives 78 keys for 71 paths. The three possible payers are 56, 110 and 114. Each pair of answers occurs on different paths at some identical key at 2. No fixed binary recoding of this payer alone suffices. The answer can come from the earlier purchase. We compare the books afterwards and assume no live message from 83 to 2.

Reverse the two buyers on fresh copies. Every return follows the same route as before the reversal. The frozen joint lookup now gets 81 right, with ten unlisted keys and no wrong answers. The [forecast](paired_plan.py) selected the labels and witness by exploring predicted paths, including the pressure tests. The native runs test those forecasts on a defined menu. The counts give no accuracy estimate for unknown preparations. Identifying a payment route alone establishes no particle identity.

## Replay

Run `python -IBS paired_plan.py` and `python -IBS dates.py` here. For fresh native settlements run `python -IB acquire_pair.py`. Each control and release repeats with the opposite service enumeration. The collectors change the closed-bank balance. The acquisition checks every final balance against the starting balances plus the collected grants at the sink. The reader reconciles both sides and payloads of each payment, including the collectors' accounts. The [archive](paired.json.gz) has SHA-256 `0931bdd61de9bcab41b484620d1eeb07d5150a7cefe5bea4ebb1407657579120`.
