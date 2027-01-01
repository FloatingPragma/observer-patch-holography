# One deposit and two forecasts of the same reply

**2a and 2b · A3, OPH-15 and OW-26.** Observer 2 sends a payment to 7. Will 7 send one back before the next such launch? For the five homes below, **58 previous yes or no answers** decide. If the payment reaches 0 and 0 pays 33, **0 can predict the same answer from 21 of its own receipts**, keeping just whether each came from 33. One fewer fails on both clocks.

One release visits all 141 recurrent lists of last issues. On two selections it also visits each of the [54 earlier four-home lists](../../../../../README.md) exactly once. No buyer has to choose a sequence or draw a grant address. The selections give **21 and 24** returns to 2. The four-home frequencies alone cannot settle what 2 will hear.

[Signed books](entries.json.gz) · [Replay and finite proofs](entries.py) · [Single deposit on a path](../../../../../../../../../../../../../../../openRSI/community/path/README.md) · [Exterior counts on trees](../../../../../../../../../../../../../../../openRSI/community/TREES.md)

[Two earlier reply bits](CLEAR.md) already mark all visits to 0. On the last payment a report at 25 can distinguish two opposite predictions of the return order.

[One more branch](FORKS.md) gives a control where the relative costs survive but the release misses two thirds of the legal lists.

## What the observers compare

Keep these Level 2 doors in their original order, with every other outlet routed to the collector X at 640. X writes no book. Use one resident at each home. Only 12 has a plus label and **10,800 extra units**, all present at opening. Let the [ordinary service rule](../../../../../../../../../../../../../../../SPEC.md) clear the bank once.

| Worker | Door 0 | Door 1 | Door 2 |
|---|---:|---:|---:|
| 12 | X | X | 25 |
| 25 | 12 | X | 2 |
| 2 | 25 | 7 | X |
| 7 | 2 | X | 0 |
| 0 | 33 | 7 | 65 |
| 33 | X | 38 | 0 |
| 65 | 0 | X | X |
| 38 | X | X | 33 |

Call a payment from 2 to 7 an **entry**. Inside, each receipt leads to one issue. Stop tracing the payment at 2 or X. Match directed issues and receipts by ordinal at both ends. Until the next entry, 2 records one if it hears from 7 and zero otherwise. At the last entry use the settled end to check absence. No future end mark enters a forecast.

At each incoming payment from 2 to 7 compare the five preceding issue doors, one per home in order **0, 7, 33, 65, 38**. The observers can assemble this list after delivery by following earlier payments. The predictors use only local prefixes. A home with no issue yet has no last reading.

## Why payments cannot overlap

This is a condition on the preparation. Count alternating service visits for the proof only. Each of 25 and 2 can receive at most two payments in a visit and clears all excess on its turn. A single entry takes at most nine further visits to exit. The reader traces every one of the $3^5$ choices of next doors. The longest route visits 7, 0, 65, 0, 33, 38, 33, 0, 7. Removing 38 only shortens the bound.

Suppose the first gap shorter than ten visits goes from 0 to $h\le8$ in relative service indices. Both launches occur at even indices. All older trips cleared by $-1$. Count every issue of 2 from 0 through $h$, including both full visits. At least four are needed to use the same door twice.

* From $-1$ through $h-1$ at most one receipt comes from 7. An old reply at $-1$ sends the new entry straight to X by the cyclic door order. Otherwise only the present trip can reply.
* Over the same at most five visits, 25 issues at most ten times, hence pays 2 at most four times. So 2 makes at most five issues. In visits $-2$ through $h-2$ it makes at most six, including at most two at $-2$ and omitting at least the final launch. At most two pay 25.
* Thus 25 has at most five receipts from 12 and two from 2. Seven issues allow at most three payments to 2. To reach four issues at 2 all bounds in this step must be attained. Worker 25 issues exactly seven times, paying 2 first and last, and 2 launches on its first and fourth issues.
* From 0 through $h-2$, 2 makes at most three issues. To pay 25 twice it must also have paid at $-2$. But 25 cannot have paid 2 at $-3$, since it pays 2 on its first issue at $-1$ and makes at most two per visit. So 7 must have replied at $-3$. No entry could follow at $-2$, since 2 cannot make three issues in that visit and its next visit starts with the launch. Hence 7 has no later old reply and sends the entry at 0 to X. This contradicts the required receipt from 7.

Missing visits before the start contribute zero. The proof works for any initial doors with this funding. With 10,800 units at least 3,600 payments reach 25, then at least 1,200 reach 2 and at least 400 reach 7.

## How 2 and 0 make their forecasts

Two adjacent homes cannot each have last paid the other on a cleared trip. The later payment would require a further issue. Exactly 141 of the 243 door lists have no such pair. The replay starts even from empty books by representing each next door by its cyclic predecessor for computation. Within eight entries every starting choice reaches this set. Every 18 consecutive entries there visit every home, so later lists use actual issues throughout.

A period of $m$ entries returning to the same doors makes whole turns $t_i$ at each home. Count its receipts. Then $3t_i$ equals the sum of the neighbouring turn counts inside, plus $m$ at 7. In the order above the unique solution is
$$
 (t_0,t_7,t_{33},t_{65},t_{38})=\frac{m}{141}(24,55,9,8,3).
$$
Since 55 and 141 are coprime, the period must use all 141 lists. Each appears once, in a single cycle. The five local receipt counts are **72, 165, 27, 24 and 9**. Without 38 the very same drive gives three separate cycles of length 18. A single one misses 36 of the 54 lists.

Read backwards from each launch in the cycle. The replay groups equal windows and checks that the indicated answer is constant within each group and sometimes differs at one fewer bit.

| Reader and question | Shortest sufficient window |
|---|---:|
| 2, did 38 last pay X? | 30 earlier reply bits |
| 2, which numbered door did 38 use? | 48 earlier reply bits |
| 2, which five issues preceded this entry? | 58 earlier reply bits |
| 2, will 7 reply? | 58 earlier reply bits |
| 0 on paying 33, will 7 reply to 2? | 21 receipt flags including this launch |

For example the lists **21221** and **21011** have identical 57-bit histories. The first sends the payment to X and the second returns it. All 141 previous words of length 58 are distinct. Any two phases eventually differ also in future replies, or periodicity would give the same past. Thus 141 distinct predictions of the indefinitely continued reply stream are necessary and sufficient on this drive. Each finite prefix can be obtained with sufficiently much funding.

When 0 pays 33, any return from that branch next takes $0\to7\to2$. If the branch collects, the next receipt at 0, if any, comes from 7. The 21 flags predict the entire remaining route. For the shorter-window control take **21010** and **21011** at that launch. Both have the same final 20 flags. Home 38 pays X in the first case and 33 in the second.

## Same four reports, different predictions

Group entries by 38's last door. Keep the four other last doors as readings. These are counts per period.

| Last at 38 | Distinct four-home lists | Replies to 2 | Total issues inside |
|---|---:|---:|---:|
| 0 to X | 54 | 21 | 111 |
| 1 to X | 54 | 24 | 120 |
| 2 to 33 | 33 | 10 | 66 |

Either collector door admits each legal four-home list once. In either selection the earlier count applies to 0 and 7. Each of two inside pairs with 0 last paying 7 allows nine exterior lists. Each of six other pairs allows six. But on **2101, 2102 and 1102** the next answer changes from no to yes between the two selections. Preserve which collector door 38 used. Its two issues have identical destinations and distinct consequences. These comparisons condition on past records. The two samples differ in work.

## Predicting the exterior count from returns

Now use **all entries**. For the interior 0 and 7 let $d$ count completions at the remaining three homes. Observer 0 can predict the ratios from its own outgoing and incoming payments over 24 turns.

| Last recipient of 0 | Interior pairs | Payments back per payment out on that branch | $d$ per pair |
|---|---:|---:|---:|
| 7 inside | 2 | — | 24 |
| 33 | 3 | 9/24 | 15 |
| 65 | 3 | 8/24 | 16 |

Here is the counting argument for every connected interior containing the entry at 7. On each exterior branch let $p$ be the fraction of legal branch lists in which the root last paid its parent, before imposing the interior door. Conditioning on the root door, a choice towards a child loses the fraction $p_j$ of that child's lists that would make a mutual pair. All other choices cost nothing. Hence
$$
 p=\frac{1}{3-\sum_j p_j}.
$$
The turn ratio of root to parent satisfies precisely the same recursion by receipt balance, starting at $1/3$ for a leaf. Thus **the fraction of payments back to the parent equals the fraction of incompatible branch lists when the parent points out**. This uses the tree structure, no exterior funding and a complete census. The counts multiply across the branches. Each outward last door multiplies the unrestricted count by $1-p$. The reader checks all seven connected interiors containing 7 against the signed trips.

For a distribution $q$ of interior lists $x$, write $q_*(x)=d(x)/141$. The exact entropy ceiling in nats is
$$
 H(q)+\sum_x q(x)\ln d(x)=\ln141-D(q\Vert q_*).
$$
At the counted reference all completions at fixed $x$ have equal frequency. The two crossing costs relative to paying 7 are $\ln(8/5)$ and $\ln(3/2)$. Moving probability from an inside pair to a corresponding crossing pair raises the interior entropy to first order by that cost per unit probability. The outside term falls equally. The tangent compares distributions on this support. The single drive supplies the reference frequencies, not an arbitrary change of weights.

The uniform law uniquely maximizes list entropy, and is the only invariant weighting on this entry cycle. On the cover by the five reports together, or by the 58 answers distinguishing them, compatible projected references give zero weighted relative entropy there. This settles that finite choice of reports, weights positive, with invariance imposed. A deterministic periodic stream has **zero entropy rate** even with unknown starting phase. This comparison leaves the [continuing program probabilities](ROUNDS.md), general A3, proper area at fixed proper volume, energy and the response of a freely released probe open.

## Checks on the law

Use seeds 1477, 1901 and 2026, both inlet orders, and both traversals of independent work. The full banks give 604, 603 and 604 entries respectively in either order. Starting at entry 67, the 58 preceding intervals are beyond the eight-entry transient. All **3,226** predictions from 2 agree with the other books. Starting at receipt 93 at 0, all **430** launches to 33 give the same remaining routes and answers as the independent reader at 2. These are repeated checks of finite cycles.

The six banks without 38 confirm the shorter period. Remove 12 instead and put the extra units and label at 25. Then 7 records **44, 44 and 46** consecutive receipt pairs without an intervening issue, for each inlet order. The single-payment argument fails on that control.

Run `python3 -IBS entries.py` for the independent service replay, the two local forecasts and the finite proofs. In the native environment `python -IB entries.py --acquire` also rebuilds all 18 banks and compares the bytes, including the reversed traversals.
