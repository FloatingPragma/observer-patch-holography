# Three receivers can agree on an interval even when individual ticks vary

**U, H and I compare the fourth and fifth payments each receives from D.** On the corrected instrument those three intervals equal the same independently purchased return. U also measures the wait from T's first reply to D's twelfth payment. Changing the guide changes that wait by up to three returns. Both conclusions allow the delay of a payment to depend on the other payments its recipient hears with it.

This is a finite implication on a prepared bounded Level 202 patch under level-indexed repair v0.1. The final law remains open. The timing hypothesis is that a passage repeats in a specified local context. Its delay includes handling. The three receivers share a driver. The calculation does not establish a proper clock, a speed through space or the mass of the optical catch.

## 2a · What the receivers compare

D (33360925) pays U (33360900), H (33360926) and I (33360914). T (33360903) receives the guide from Y (33360896) and pays U. Denote the fourth D receipt at H by H4, and similarly for the other receivers. Match payments on each directed contact by ordinal within the release. No origin of time transfers between releases.

On separate calibration purchase 700 let **R** be H8 to H9 and **C** be U's wait from its sixth T receipt to U14. Both are positive spans on local books. U7 to U8 and I11 to I12 on that purchase also equal R. In the table m counts D receipts at U through the first T reply on a flight. The last column gives the interval at U from that reply to U12.

| Extra guide returns | m | Wait at U |
|---|---:|---:|
| 0 or 1 | 8 | C + 3R |
| 2 | 9 | C + 2R |
| 3 | 10 | C + R |
| 4 or 5 or no launch | 11 | C |

The wait gives four answers. The [comparison of two books](JOINT.md) distinguishes all seven preparations. In particular a reply can arrive when X is empty. The readings alone cannot identify the original deposit.

### Allowing the receiving instrument to change the delay

This calculation follows inspection of the experiments below. Use the eight D purchases and the [eighteen B purchases](../../../../../duration/free_turns/WEIGHED_PERIOD.md), within three contacts of D. Use the [individual payment comparison](../../../../../duration/free_turns/PAYER.md). Each receipt in a consecutive run of receipts at a station supplies a passage to each of the next consecutive issues, up to three. Skip the first such intake at each station because an empty station can keep a payment. A passage runs from the funding receipt to the **delivery** of the issue. Keep the payer, station, ordered intake, destination, issue count capped at three and issue position. Add the entire ordered intake at the destination and the position of this delivery in that intake. Only identical arguments require equal delays. No two receipts have to share a date.

Each path between two receipts gives a signed sum of delays. Equate sums along alternative paths in each calibration book separately. Eliminate over the rationals. A subset of these equations suffices for the positive results. The [reader](rate_context.py) uses no flight equations in this calibration. It withholds T's book on each corrected flight and uses no passage ending there. It proves the last column on all 384 releases. The comparison with a longer guide is an interval **difference** measured against the same C. The table is a deduction on the recorded sample. The counts and the clock tests under the original delay rule were fixed before each corresponding run.

For the three early intervals it takes just seven passage equations on a flight. Let A and B be D's first receipts from H and I respectively. A precedes the fourth payment to each receiver. I4 leads back to B and B leads to the fifth payment to each receiver. Write d(s,t) for the corresponding delay. For each receiver Z the equations give

    time(Z5) − time(Z4) = −d(A,Z4) + d(A,I4) + d(I4,B) + d(B,Z5) = R.

The first two terms cancel at I. The last equality in each case follows from the separate purchases. These readings precede T's first reply on U's book. They supply a local reference even when later marks are uneven.

**Why individual late ticks can vary.** Start with the strict dates below. Postpone a D receipt at U by a small positive amount exactly when U hears T next, with no issue between. This changes a delay ending at U by a flag in the destination intake. For a delay starting at that receipt the same flag is in the source intake. The change therefore respects the enlarged repeatability rule. The original strict order has positive slack on these finite books. For example, the midpoint construction below has integer dates in units of 1/72 of a return, so a shift of 1/144 suffices. U's mark m moves and mark m+1 does not. The T receipt and U12 stay fixed, as do the markers defining R and C. Thus equal late ticks need a stronger premise than the table does.

## 1 · How the clock can hide the guide

The [rate test](RATE_PLAN.md) and [door control](COMPENSATE_PLAN.md) use 25 and 28 extra grants at D. The [diversion](DIVERT_PLAN.md) also uses 26 and 29. Each power covers twelve guides, X present or absent, two optical senses and both intake orders at T. Each release settles freely. Widths nine and ten agree with opposite scans. These are counts of settings, with no sampling error estimate.

| Preparation | Original reader correct | All nine intervals with T and U withheld |
|---|---:|---:|
| H empty, door zero | 192/192 | 192/192 |
| H full, door zero | 192/192 | 0/192 |
| H full, door one | 192/192 | 0/192 |
| H full, door two | 168/192 | 192/192 |
| H full, door two and K diverted | 384/384 | 384/384 |

The last column concerns the original delay rule below. A missing comparison leaves different dates possible. Every first reply count m was correct.

H normally keeps its first receipt. With a resident and its opening door moved one position back, H pays 33360921 on that receipt. K (33360898) can then return a payment to T before T pays Y. Across the 192 door-two cases T's full book differs from the empty-H control in all 192 and U's differs in 144. In 16 four-return cases T has six entries before paying U, outside the reader's domain. In eight five-return cases the reader reports a blank. T pays into Y before the side return reaches Y. The records identify the incoming routes and leave the origin of the next issue ambiguous. At power 25 a live and a vacant launch even agree on T's entire book and U's prefix through the first reply.

Keep H full on door two and buy one turn at K. Retire the payment and the preparatory deposit so K starts empty. Its first issue goes to 32674309. No K payment reaches T before T pays Y. The unchanged joint reader recovers all seven answers. This paid change affects the apparatus. It leaves the law unchanged.

## 2b · What the original delay rule determines

First omit the destination intake from the delay arguments. Train on purchases 700 through 707 alone. H3 to H4 on 700 supplies the unit. Adding B purchase 194 within seven contacts of D equates it to the earlier B return. The [reader](rate_read.py) tests four consecutive U intervals from U8 through U12 without T's book. It then removes U's book too and tests all three consecutive intervals from marks 9 to 12 at each of U, H and I. The sender's book specifies a payment and its ordinal even when the recipient is withheld. The full audit checks that the recipient actually heard it.

When H starts full on door zero or one, U10 to U11 loses its comparison with both books withheld. With U restored but T withheld, the four U intervals follow in 72 of 192 cases per door. In the other 120, m equals 11 and the U10 to U11 comparison remains missing.

**How many more equations suffice?** Count one equation for a single passage at T or U. Grant all other passage equations and all strict orders for free. For this follow-up use the eight purchases plus 194 within four contacts, replayed separately for the two T priorities. Use the notation DU10 for D's tenth payment to U.

* If m is below 11, add DU10 to UD4. This one equation suffices on 144 releases.
* If m is 11, link DU10, UT3, TU1, UD4 and DU11 in that order. Traverse the final passage backwards. These four equations suffice on 240 releases.

The reader checks all nine intervals after adding the stated equations. For necessity, give edges at T and U cost one and all other edges cost zero. The least cost from DU10 to DU11 on the entire release is one or four respectively. With fewer equations the two receipts lie in separate connected components. Shift all receipt dates of one component by the same sufficiently small amount. All selected differences and strict orders survive while the gap changes. If no delay equalities are required, even one isolated receipt can move this way. The bound counts equations in this comparison. It gives no minimum number of messages.

### Two free fractions

On 700 let q be the interval from U2 to the second T receipt at U. That receipt precedes U3. The equations identify q after mark m on every flight. Let h be the [earlier gap at T](README.md#how-precise-is-this-comparison) on 194. In return units **every pair 0 < h < 1 and 0 < q < 1 is possible**.

The [date checker](rate_bounds.py) uses the integer payment labels of the [order construction](windows.py). At a label 2r an even register issues at r. The odd destination hears it at r, except T's last input slot which hears it at r+h. At label 2r+1 an odd register issues at r, or r+h at T. The even recipient hears it at r+1, except U's first two input slots at r+1−q. T is U's last input. These limiting assignments satisfy weak order at all four corners of the square and respect the repeated delays. The checker verifies each issue, delivery and local order separately, keeping changed T priorities distinct.

The midpoint of the two assignments in the earlier construction gives one strictly ordered interior point. For any requested point in the open square, give that strict point a sufficiently small positive weight. The remaining point is a convex combination of the four corners. This preserves every strict order and gives the requested pair. No payment label supplies a measured date.

## Replay

Run the following commands in this directory. The first two use the standard library. The others use the native environment. The [collector](rate.py) compares decompressed contents. The [reader](rate_read.py) pins their SHA-256 digests.

```sh
python -IBS rate_read.py
python -IBS rate_context.py
python -IB rate.py
python -IB rate.py --compensate
python -IB rate.py --divert
python -IB rate.py --reverse
```

[Calibration and first flights](rate.json.gz) · [Both doors](compensate.json.gz) · [Diversion](divert.json.gz) · [Reversed calibration](reverse.json.gz)
