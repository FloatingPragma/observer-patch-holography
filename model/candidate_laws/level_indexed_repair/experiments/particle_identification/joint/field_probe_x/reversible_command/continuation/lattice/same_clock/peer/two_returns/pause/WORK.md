# Seven bill changes identify both return phases

[How to read the relative phase without knowing where a turn began](harmonic/README.md)

**2a · Work and local readings.** P can infer which of two branches pays in each of the next groups from seven odd or even changes in the bill for the same job. In the [two Level 202 placements](README.md), this also fixes the relative phase and the starting position within a turn. P needs no common time with either payer. The experiment uses level-indexed repair v0.1, a reference candidate. The final law remains open.

## What P can buy

P is 662994 or 1728332 and counts receipts from H, respectively 662999 or 1728345. Keep the [opening](../PLAN.md) with 321 units at P, H and D, one at each of S, X, F and Y and all hands at zero. Use four releases per placement.

| Relative setting k | Intervention |
|---:|---|
| 0 | None |
| 1 | Give F two units after group 16 |
| 2 | Give F two units after group 2 and two more after group 5 |
| 3 | Give Y two units after group 16 |

On a separate copy after each complete group from 24 through 32, P buys 360 issues. Its payees keep the proceeds without returning anything. Supply one fresh unit whenever P is down to one. Let B be the number of fresh units requested. Discard the copy after the purchase.

Each group in the test has three issues and one receipt from H. Write s and f for the two bits saying whether S and F paid in that group. Neither pays twice. No one grants units directly to P. Therefore P spends **2 − s − f** more units than it receives. Each test purchase finishes with one unit and the same hand as it started with, so this deficit is exactly the increase in B. The bill changes by an odd number precisely when one of S and F pays and the other does not.

## Reading the two phases

The [contact records](../README.md) and [repeated grants](README.md) give two templates on groups 25 through 88. The slow answers repeat 10010100. The fast answers repeat 1110. If the slow sequence starts at position x counted from zero, start the fast one at x + k. Read cyclically. The four settings give the following price changes for x = 0.

| k | Changes in fresh units | Parities |
|---:|---|---|
| 0 | 01111012 | 01111010 |
| 1 | 01201021 | 01001001 |
| 2 | 02101111 | 00101111 |
| 3 | 11102011 | 11100011 |

**Take seven consecutive parities.** Among the four rows of bits in the last column read at all eight starting positions, each such word occurs exactly once. This finite comparison recovers both k and x. The [replay](work.py) enumerates all 32 entries and all 16 ways of writing one fixed bit from each pair of answers. Only this parity and its complement distinguish every entry in seven successive groups.

Even six complete pairs give just 28 different words. For example, (k,x) equal to (0,4) or (1,7) gives 01, 11, 01, 00, 11, 01 in both cases. The next pair is 01 in the first case and 11 in the second. The next bill increases by one or zero respectively. This proves minimality for consecutive groups with unknown setting and unknown position. Knowing the group number or retaining an outside signal changes the question.

## Comparison with the bids

Use just B at groups 24 through 31 to form the seven bits. Recover k and x, then predict both addressed streams and the full increase in B at 32. The purchases and the addresses come from separate copies of each release. The comparison uses the recorded templates, so it tests the implication on these histories. It gives no estimate of the chance of success on a different preparation.

| P | Recovered x at group 25 | Predicted changes at 32 for k from 0 to 3 | Recorded changes |
|---:|---:|---|---|
| 662994 | 0 | 2, 1, 1, 1 | 2, 1, 1, 1 |
| 1728332 | 7 | 1, 2, 1, 1 | 1, 2, 1, 1 |

The [bids for k = 2](second_bids.json.gz) give 60,60,62,63,63,64,65,66,67 at the first placement and 60,61,61,63,64,64,65,66,67 at the second. The [other bids](../bids.json.gz) start from the [group 24 purchases](../books.json.gz). All 64 consecutive price changes agree with the separate contact counts. Across the eight unspent histories, all 464 seven-group windows of contact parity recover the correct phase. Those windows overlap. Direct purchases cover only the stated nine endpoints per release.

## Counting complete turns

If only the two phase readings survive, a whole turn can go missing. The **amount** on the bills distinguishes such turns. Assume the same template continues through the gap, without an outside grant at P. Each eight groups adds 16 − 3 − 6 = 7 fresh units to the price. Recover the phase x at the start of the interval from its first seven bill changes. Recover z at the first of its final seven groups from the contacts. Their settings must agree. The length modulo eight is r = (z + 7 − x) mod 8. Sum the first r predicted price changes, giving R. Subtract R from the full price change and divide by seven. The result counts complete turns.

At 662994 in the free release, take the group 24 bid of 62 and the group 87 bid of 116. The two phases give r = 7. The residual groups cost five. This leaves 49, so P must have recorded seven full turns and seven more groups. The identical last seven answers eight groups earlier would cost seven fewer units. The comparison recovers 63 and 64 groups at the two late bids across all six releases with late purchases. The local contact numbers check the inference. The late bills for setting 2 are outside this comparison.

The phase identifies a setting modulo four. The reconstruction counts active groups with net spending. A silent wait costs nothing and a cycle with three issues and three receipts has zero net cost. The result leaves equal durations, an energy unit and quantum coherence open.

Run `python3 -IBS work.py` here for the records, decoding table and controls. Run `python3 -B bid_probe.py` with the native simulator dependencies to repeat the k = 2 purchases in both service orders. The full payment histories must agree with the [original two-grant runs](pulses.json.gz).
