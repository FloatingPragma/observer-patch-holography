# A phase measurement chosen by two first receipts

[Six settings at the junction](ORIENTATIONS.md) test the orientation weights and determine every balanced reading from three-sign frequencies.

**2a and 2b · A new question on one preparation.** On complete Level 4, observer 1028 reads three payments. On two bounded Level 202 patches, observer 32674306 does the same. An extra comparison inside the source gives these readers four measurement directions beyond the reach of any experiment on the [finished source](../LIMIT.md). The controller compares two private records after writing and before the final gate closes. No change to repair is required.

[Prior predictions](PLAN.md) · [Native records](books.json.gz) · [Which quantum measurements follow](EFFECTS.md) · [Two tests of the source](splits/README.md) · [Can the clock resolve half a turn step?](CLOCK.md)

## What the buyer learns

Use the [same measured timing preparations](../../../../../two_returns/orbit/source/DETECTOR.md) as before. The experimenter translates each preparation into writer instructions. Count the same 32 entries once per question, on separate copies. The translation and the counting weights are supplied.

| Units at S, X | Reference Z positive | New question positive | Reverse the controller |
|---|---:|---:|---:|
| 0, 3 | 8 | 8 | 12 |
| 1, 2 | 8 | 16 | 4 |

The new question detects a difference with the original reference frequency held fixed. The two timing preparations also have identical earlier L and R frequencies. A comparison on the five sharp axes below distinguishes this instrument from simply choosing between the earlier questions.

## A worked receipt

In the [three-pair apparatus](../../README.md), each pair can transmit one of two signs. With straight writing a split means the signs are opposite. After writing, the middle pair's first member and its first relay each have one receipt. Compare whether their masks contain all three labels. If their answers agree, have relay zero pay the gate first. If they differ, have relay one pay first. Complete all the ordinary gate payments. Leave the other pairs straight. Fund the **first, second and second** members respectively. This is setting `010` in the new books.

Take instruction `50` on Level 202. Observer 33363970 has entry `1c` and 33360927 has `2b`. Their masks are 3 and 5, so both answer no. The junction reads `2b 1c 38 3d 39`. The first, second and fourth entries are the three receipts. Their masks are 5, 3 and 7. Counting 7 as minus, the product is minus. Reversing the controller changes the first entry to `3b`. The product becomes plus. The ordinary Z control gives plus for this instruction.

The controller makes a laboratory comparison. We have no native message carrying that decision between these private stations. Nothing about the controller's schedule supplies a duration. The buyer reads only the third receipt and its earlier book.

## What changes inside

Write the split bits as a,b,c of weights 1,2,4. The two private answers differ exactly when b is one. At the second member of the middle pair the sign ordinarily flips by b in straight order or c with the relays exchanged. The controller therefore flips it by b AND c. The last pair contributes c. The product changes from Z exactly when c is one and b is zero. Among the five enrolled splits this singles out 5.

| Positive preparation | Z | L | R | M | N | T |
|---|---:|---:|---:|---:|---:|---:|
| Positive answers | 28/32 | 16/32 | 4/32 | 16/32 | 4/32 | 56/64 |

For the exterior readers **all** recorded payment words together have the same distribution on each equal mixture of opposite preparations. This holds separately for each setting. Disclose the private decision and that agreement fails. The two private answers differ on 3/4 of the balanced Z trials and 1/2 of the balanced L trials. The distinction matters for any physical account of who can read the private records.

## Replay

Run `python3 -IBS test_balance.py` and `python3 -IBS splits/check.py` here. The [reader](verify.py) replays all 1,536 new trials, with 114,176 payments, using the [original payment audit](../../read.py) and reconstructs the response from the buyer's three receipts. The first and last payer choices and the two comparison rules give eight settings. In the new three-digit names, one in either of the first two places selects the second member of the first or last pair. One in the final place reverses the comparison. The middle pair always pays from its second member.

In the [native environment](../../../../../two_returns/README.md#replay), run `python3 -IBu acquire.py` to reproduce both service orders and verify the archive. The two orders agree on every recorded payment. Fresh copies for different questions and reusing instructions in a census do not supply independent physical draws.
