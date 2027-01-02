# Who receives a payment at the same stop as 112?

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · seed 1477.** On 77 reserved purchases the comparison predicted the exact receipt number and ordered list of payers at observer 81 in **77 of 77** cases. The best constant answer got 34. The prediction uses another purchase at the same opening, before a local request changes the traffic. It requires no assignment of elapsed time. The duration of a handoff, the physical geometry and the final law remain open.

## What changes

Start from [the moved purchases](ANSWER.md) at ordinary priority. On a matched copy, 233 asks for two extra units on receiving its fifth payment, before paying anyone else. The question is whether 81 receives a payment from 112 alone, with 54 or with 108. Score the exact close and its ordered list. Also require this route of first-service matches in the changed experiment.

    233[5] → 186[13] → 145[19] → 186[14] → 149[20] → 112[37] → 81

This is a route in the signed payments. No identity attaches to a unit at a meeting. The detector reconstructs the comparisons from several books after the purchase. They are not live packet fields.

## The rule on opening A

Use the [reserved menu](INSERT_PLAN.md) of all pairs of extra units among the original twelve buyers, allowing repetition except the previously studied pair 0, 0. Use only the ordinary books. For a close $x$ take all directed paths of exactly $d$ first-service handoffs ending at $x$. Read the receipt number at the source **14** when exactly one close there starts such paths.

1. At 233[5] read this mark at depth 81. Call it $m$.
2. At 81[49], 81[50] and 81[51] read the marks at depth 87. The six additional handoffs correspond to the proposed route.
3. Find the last of the three with mark at or below $m$. Predict the next credit number. If the mark equals $m$, take the payers at that stop and append 112. Otherwise predict 112 alone.

Require increasing reports and the first strictly below $m$. Missing inputs or any miss on the route count against the forecast. Here is the full score from [the reader](insert.py).

| Reports relative to $m$ | Predicted close | Ordered payers | Correct on A |
|---|---:|---|---:|
| lower, higher, higher | 50 | 112 | 5 of 5 |
| lower, equal, higher | 51 | 54, 112 | 20 of 20 |
| lower, lower, equal | 52 | 108, 112 | 34 of 34 |
| lower, lower, lower | 52 | 112 | 18 of 18 |

Using depth 81 on both sides gives **5 of 77**. The hypothesis and rule were fixed before running the new responses. The cases differ in funding on one opening. They are not independent samples of different universes.

## Why this works

There are two separate facts to check. The reports order arrivals. The intervention has to supply one new arrival without disturbing the existing ones first.

**Order.** Use the [corrected handoff count](../../../../../openRSI/switch/transit/intake/dial/returns/chain/README.md) $D$ starting at the marked purchase. The leading issuers are the same six buyers and the local grant comes [before service](../../../../../openRSI/switch/transit/intake/dial/returns/chain/ADD.md). The hypotheses of that counting argument apply. In particular each selected arrow advances $D$ by one. At any occupied reader successive closes have strictly increasing counts.

Write $a=D(233[5])$. A mark $m$ over 81 handoffs gives $a=D(14[m])+81$. For a report $n$ at the destination over 87 handoffs,

$$
D(81[j])-(a+6)=D(14[n])-D(14[m]).
$$

The sign follows from the order at 14. Equality locates an intake. This argument uses the order of the service counts. The difference on the left has no calibrated duration. For the all-lower case check also that the next ordinary payment arrives after $a+6$.

**One new payment.** The following finite conditions suffice. They can be checked in the ordinary comparison using the local doors and declared preparation. At count $a$, 233 receives from 186 and pays 284 once. It has no further ordinary business through $a+5$. The readers 186, 280, 145, 337, 149 and 112 are silent from $a$ through $a+5$. Each except 337 has previously paid and is occupied. Observer 337 starts empty, receives no initial grant and has no earlier receipt. Check the next doors from the last payments in the ordinary books.

| Count relative to $a$ | New activity |
|---:|---|
| 0 | 233 still pays 284, then also pays 280 and 186 |
| 1 | 280 pays 337 and 186 pays 145 |
| 2 | 337 keeps its first receipt and 145 pays 186 |
| 3 | 186 now pays 149 |
| 4 | 149 pays 112 |
| 5 | 112 pays 81 |
| 6 | 81 receives the extra payment |

To prove the table, at the launch the two added payments fit the three available doors. At each subsequent line the only new inputs are the preceding line's extra payments. A silent occupied recipient now has exactly one unit to pay. It advances one door. The second payment by 186 therefore uses its second new door. At 337 one incoming unit leaves no payable surplus. Every other reader has the same inputs and issues through this line by determinism of the local service. This proves the next line by induction. At 81 the original payments through count $a+6$ survive. They come before 112 in the receiving order. Inserting that one new receipt proves the rule when the ordinary close numbers bracket the insertion as above.

The [check](insert.py) derives the next doors and the insertion from the ordinary copy. It then compares every signed entry before the arrival on both copies and checks the actual detector record. All **77 A pairs and 81 B pairs** satisfy the stated local conditions. The path length alone would not have established the response. Another active payment at a relay could change its next door.

## Development on opening B

The first 45 replies with buyer 71 established the route during [the timing test](ANSWER.md). We then fixed a [first forecast](MEETING_PLAN.md) for a further 36 replies with buyer 50. That rule required three reports from 14 at 233, all with three receipts ending at payer 31, at depth 81 or 85. It allowed no answer before credit 51. The [first reader](meeting.py) gives **32 of 36**, against 18 for a constant answer. Using the same depth at both ends leaves all 36 outside the table.

* Extra buyers 5, 31, 50 and 5, 46, 50 gave 54 then 112 at 51. Buyers 14, 31, 50 gave 108 then 112 at 52. All three failed the source selection.
* Buyers 31, 44, 50 gave 112 alone at 50. The original prediction table omitted this possibility.

These four misses motivated using only the source report at 233[5] and permitting the earlier insertion. Retrospectively the new rule gets 36 of 36 on this set. Only the subsequent A test reserves fresh cases for the revised rule.

## When moving the request removes two arrivals

A test on B suggested a limit to the insertion argument. After a reader makes an extra payment, its next door can change. If it receives again soon enough, an ordinary payment can go elsewhere.

We [fixed a new test](INSERT_PLAN.md#a-control-that-changes-the-senders-next-door) on the 77 A pairs and moved the request to receipt **four**. In the ordinary books trace exactly 81 handoffs back from 233[4] and 233[5] to 14. Count the difference in receipt groups at 14. Predict a loss for a gap of at most two groups. For the check, compare all signed deliveries by receiver, payer and relative $D$ label from 233[4] through six handoffs later.

| Group difference at 14 | Cases | Missing at their ordinary labels |
|---|---:|---|
| 2 | 12 | 233 to 284 at five, 284 to 237 at six |
| 3 | 55 | None |
| 4 | 10 | None |

The prediction identified all twelve losses of the pair and all 65 unchanged sets of ordinary arrivals. A constant prediction reaches at most 65. The calculation counts a delivery at a different label separately.

**Where did the payments go?** In all 77 comparisons the ordinary route is 233[5] to 284[2] to 237[4]. With the earlier request it starts at 233[4] and reaches the very same local receipt numbers. The reports from 14 at depths 82 and 83 now match the earlier source mark. The two deliveries have moved forward in the order. With a gap of $g$ groups, the two ordinary labels relative to 233[4] are $2g+1$ and $2g+2$. With the request at 233[4] they are one and two. Only the twelve cases with $g=2$ have both ordinary labels inside the six-handoff window, at five and six. This last route comparison was made after scoring.

The [changed books](earlier_trigger.json.gz) agree in both traversal orders. The counts at 14 and the $D$ labels can both track the same service order. Their agreement tests the response to the intervention. It leaves the physical length of a wait open.

## What is timed?

[The other payer at 81](PEER.md) provides a timing comparison at 54 that omits all timing equations touching 81 or 112. Its two new menus test how often the required pair of payers appears.

The earlier B comparison also tested a [relative-rate hypothesis](../../../../../openRSI/switch/transit/intake/dial/rates/README.md). In 33 cases there were three selected source readings. Number the consecutive receipt groups at 14. Under signed handling on the arrows in the payment past of 233[5], **excluding all arrows touching 233**, differences of those group numbers give both source spans in reference rounds. If the three same-depth reports preserve a common relative rate from 14 to 233, their ratio predicts the middle fraction at 233.

In nine of those 33 the later external comparison at 186 with directed prices determined both spans. The predicted counts agreed in all nine. In the other 24 that comparison left at least one span free. In three further cases 186 supplied both but the source test had no answer. Allowing signed handling in the later comparison left no case with both spans fixed. A uniform-delay witness can explain the agreement, so it cannot establish a physical rate. The measured coincidence above needs neither the relative-rate assumption nor equal physical delays.

## Replay

Run **python -IBS meeting.py** for the [first 36](meeting.json.gz), **python -IBS insert.py** for the [77 pairs](insert.json.gz) and local checks, and **python -IB meeting_native.py** for [both traversal orders](meeting_native.py) with native dependencies. The B comparisons also use the earlier [ordinary](clocks.json.gz) and [answer](answer.json.gz) books. The readers replay purchases independently from the marked cut.
