# Can an earlier mark predict the return and two other clock comparisons?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 q97.** When observer 110 receives credit 18, it already has a mark from 215. On **24 of 25 new purchases** that mark predicted the credit number that 79 would send to 110 at credit 22. The best constant got 14. Even keeping all the measured marks in this test through credit 21 leaves two purchases indistinguishable that give different replies.

The same prediction gave both duration ratios on **23 of 25** purchases if a station can charge more or less for a larger intake as in the [handling model](HANDLING.md). This comparison omits all timing equations touching 215. If handling extra receipts can only cost time, both ratios follow on 24. The 25 purchases form a finite family of related interventions. These counts give no frequency estimate for other openings. The final law and the conversion to proper time remain open.

## What was registered

Start with the [openings A and B](../../../../../openRSI/switch/transit/intake/CLOCK.md) after 18's credit 57, with seven units per buyer and one moved from 46 to 14. At each stage distribute the additional units among 0, 5 and 14 in every possible way. A label such as A 0–0–5 assigns two to 0 and one to 5. Each stage has its own forecast recorded before acquisition. The first two supply discovery cases for later rules.

| Plan | Extra units on A, B | Purchases | Input at 110 | Prediction |
|---|---|---:|---|---|
| [First](COMPARISON.md) | 2, 1 | 9 | Fixed table from five earlier books | Four local words, four mark pairs, three equalities |
| [Next](NEXT.md) | 3, 2 | 16 | Mark of 33 at credit 21 | Two intakes if 77, one otherwise |
| [Earlier](EARLIER.md) | 4, 3 | 25 | Mark of 215 at credit 18 | Two intakes if at most 11, one otherwise |

In the last two stages call the predicted count $n$. Predict that 110 will pay 79 after credit 21 and see $34+n$ from 79 at credit 22. Use separate registrations for the earlier mark and the reply, matching identical settled words at all addresses. The reply is an actual delivered mark on that repeat. No future item or opening label enters the forecast.

Each stage ran twice with opposite priorities at 27. In each, both service traversals reproduced the same books per registration. The results below hold at either priority. Repeats are checks on the procedure and do not increase the number of predictions.

## The two observed ways to reply

There is a direct local reason for the extra credit. At 79, after paying 52, the next doors are 108, 110 and 52. Read the actual sequence beginning with 79's credit 34. Braces group consecutive receipts.

| Incoming and outgoing at 79 | Actual intakes $N$ through reply | Mark on the reply |
|---|---:|---:|
| Receive {52, 110}, pay 108 and 110 | 1 | 35 |
| Receive {110}, pay 108, receive {52, 108}, pay 110 then 52 | 2 | 36 |

In the first case 79 has two payments available in one service. In the second the first service reaches only 108. Paying 110 requires another intake. The [checker](compare.py) matches the payment of 110 to the indicated receipt at 79 and the payment back to the next receipt at 110. It checks both the local alternatives and $34+N$ on all fifty purchases. The number of intake groups is a retrospective reading. It is not available for the forecast.

## What the matched payment paths imply

Use $D=[21,22]_{110}$, $E=[19,20]_{145}$ and $J=[7,8]_{186}$, with endpoints numbered by lifetime credit. Keep all prices local to a purchase. Give the observer comparing paths the signed books without the forecast or the reply marks. In the last stage also remove every timing equation incident to 215. For each comparison verify a strictly ordered solution, then eliminate loop differences with integer arithmetic.

**On 48 of the 50 books the signed model forces $D=NE=NJ$.** The ratio here uses the actual number of intakes. On the other two, B 5–5 in the second stage and B 14–14–14 in the third, $N=1$ and the remaining freedom is
$$
 E-D=J-D=h_{145}(2)=-h_{52}(2).
$$
Here $h_u(2)$ is the sum of the sending and receiving adjustments for a double intake. If both adjustments are nonnegative the difference vanishes. With speedups allowed the checker gives strict dates with $D=20000$ and $E=J=20001$ on each exceptional book. The two contacts can thus give a genuine ambiguity. The values illustrate an alternative assignment of dates. No observer has measured these numbers as elapsed times.

## Forecast results and misses

* **First nine.** The fixed table gave 34 of 36 local words and 32 of 36 mark pairs. Advancing the first mark by one predicted only two second marks. Of 27 proposed equalities, 21 followed. On A 0–0 and B 0 the two receipts at 33 came together. Credit 86 was no longer a close. Both other intervals were half of $D$. These two misses suggested the test at credit 21.
* **Next sixteen.** The earlier mark at 21 predicted 15 replies and 15 intake counts, against ten replies for the constant 35. Both duration predictions followed on 14. A 0–0–0 produced a new mark 78 and the forecast missed the reply. B 5–5 gave the signed ambiguity above. The grouping at 33 was correct on 13. A 0–0–5, A 0–0–14 and B 0–0 gave separate receipts despite the prediction that they would arrive together. In all sixteen the payment order places 110's credit 21 before 33's credit 87.
* **Earlier forecast on twenty-five.** The mark at 18 predicted 24 replies and 24 intake counts. It gave both duration ratios on 23 books under signed handling. A 0–0–0–0 gave 11 but only one intake. B 14–14–14 was the other ambiguity. The replies consisted of fourteen 35s and eleven 36s.

**How much could a different decoder improve?** On A 0–0–0–0 and A 0–0–0–5 the signed book at 110 and both histories of marks from 215 and 79 agree all the way through credit 21. The next replies carry 35 and 36. Grouping all 25 by those prefixes and allowing the majority answer in each class gives at most 24 correct for any deterministic decoder of that input. This limit pertains to the named registrations and data. A different source of reports may separate the pair.

## Reproduction

Run **python -IBS compare.py** here. It replays the purchases from the cut and checks the archived digests, predictions, path equations and alternatives. Run **python -IB partners.py** with the native dependencies for the [nine](partners.json.gz), then use **--next** for the [sixteen](next.json.gz) and **--earlier** for the [twenty-five](earlier.json.gz). The [acquisition](partners.py) repeats the preparation and settlement. The two pairs of observers on the first stage are 110 with 33 and 186 with 145. The second stage adds 110 with 79. The third uses 110 with 215 and 110 with 79.

A directly counted extra intake predicts a relative duration under a specified delay assumption. That leaves open how much is travel and how much is service. To test that identification requires a timing comparison outside this family of contact prices.
