# Who pays alongside W?

**2a and 2b · Whole Level 0 opening 5007 · OW-03.** W sees exactly the same repeating word through clearance on twelve bids. The two receivers of W's payments can still see **three different joint outcomes**. One early intake at observer 13 distinguishes all three. On the original three bids W can make the prediction itself. No test here needs a pulse after release, a duration per service or a common clock.

[Original free releases](README.md) · [New books](control.json.gz) · [Native acquisition](acquire_control.py) · [Independent comparison](control.py)

## The question for 22 and 28

After the occupied opening clears, pay 25 once and then the chosen bidder once, clearing each time. Admit 96 at 0 and 96 at 1 together on one copy, 102 each on another. Run ordinary service to clearance. Use both intake priorities and both worker traversal orders.

Number contacts from this release. W is worker 35. At **22** find the twelfth payment received from W. At **28** find the eleventh from W. Each receiver names the **other payers in the same intake**. An intake is a maximal uninterrupted run of receipts in that receiver's own book. A received unit must cause an issue at the next sending opportunity before another intake, so issues separate the groups. For three more comparisons advance both directed payment numbers by two each time.

## What W can read on the original bids

On [the existing books](books.json.gz) consider only the paired releases with no further grants. W reads the intake containing receipt 33, then 39, 45 and 51 on its own clock. The following retrospective rule gives all four comparisons for every size and priority.

| W's intake | Alongside W at 22 | Alongside W at 28 | Bid |
|---|---|---|---|
| Both 22 and 28 | 13 | 15 | 21 |
| Only 22 | 13 and 21 | 31 | 22 |
| Only 28 | Nobody | 15 | 32 |

W's first issue closing this intake is the dispatch being tested at 28. Its next issue is the one being tested at 22. The comparison uses W's readings through that first dispatch, before the two registrations. In ordinary priority the first two bids have identical payer names over receipts 31–54. The grouping matters. Extending this table to the entire menu succeeds on only eight of 38 bids.

## A control that keeps W's whole word

The following three predictions were fixed from a calculation with the independent service reader before collecting the new native continuations. The prediction and archive are published together. The test used the first pair of directed payment numbers. The later three pairs give the same results.

| Bid | Size of the intake containing receipt 6 at 2 | Alongside W at 22 | Alongside W at 28 |
|---|---:|---|---|
| 3 | 3 | Nobody | Nobody |
| 14 | 2 | Nobody | 15 |
| 16 | 1 | 13 | 15 |

All three pass at both sizes and both priorities. W has no contact during either setup payment. At a fixed size and priority every byte of W's released word agrees across these three bids. The native replay also compares the digests of the ordinary exported journal of W from opening through clearance. These are observations available through that interface. They do not include a hypothetical record of every passing packet or of silent intervals.

Even starting **after** the issues closing the selected intake at 2, follow the next possible payments on 2 → 13 → 22 → W. Match each issue to its receipt by directed ordinal, continuing only after that receipt. This path reaches W by its eleventh signed contact. The first two dispatches under test are at W's contacts 66 and 68. No clock synchronization is needed for this ordering.

## Which preparations can be recognized?

We then checked all 38 possible bids. The rest of this analysis is retrospective. At W write an incoming payment with a plus and an issue with a minus. Use C for collection. The word

    +28 −22 +22 −C +28 −28 +22 −22 +28 −C +22 −28

repeats exactly 16 or 17 times on the twelve bids below, from the first contact to clearance. At fixed priority and size even the complete compact word at W leaves three possible joint outcomes. Observer 2's table fails, for example, on bid 23 where it sees size three but 15 joins W at 28.

| Bids | Payers in the intake containing receipt 11 at 13 | Alongside W at 22 | Alongside W at 28 |
|---|---|---|---|
| 3, 6, 7, 10, 20 | 22 with just one of 2 and 14 | Nobody | Nobody |
| 14, 23 | Both 2 and 14, possibly also 22 | Nobody | 15 |
| 16, 19, 29, 30, 34 | Only 2 | 13 | 15 |

One three-valued report suffices on this class and two values cannot distinguish three outcomes at a common W word. Among all 38 workers asked about **one** intake at a fixed receipt number through 11, the only successful choice is worker 13 at 11. The check allows ordered payer names and the position of the specified receipt in its intake. It does not cover combinations of earlier readings.

**A fourth outcome before the dispatches.** At W, five copies of the displayed word identify exactly these twelve bids **and bid 11**. All thirteen words still agree through contact 68. Bid 11 has 13 alongside W at 22 and nobody at 28. It first separates at contact 69 under ordinary priority or 70 under reversed priority. W can therefore recognize the twelve-bid domain in time for the next comparison at dispatches 78 and 80, but too late for the first.

For the earlier comparison all four answers are possible, so any exact supplementary report needs at least four values. A joint reader can use two binary questions. Ask whether 13's selected intake is a singleton. If yes, 13 joins W at 22. Then 15 joins W at 28 exactly when **33's first intake** is single. If no, nobody joins W at 22, and 15 joins W at 28 exactly when both 2 and 14 are in 13's selected intake. These are comparisons of earlier records. The experiment supplies no new communication channel. After the closing issues, the paths 13 → 22 → W and 33 → 24 → 27 → 36 → 31 → 28 → W reach W by contact 15 and at contact 17 respectively.

## The smallest report for both experiments

Use matched copies of one of the twelve bids, at fixed size n per donor and priority. On one copy read both companions as above. On the second give W three at the end of the intake containing its receipt t, with t equal to 30 or 36. Ask the [two questions from the intervention](whole/README.md). Does receipt t+1 have company in its intake? Does t+5?

Three earlier yes-or-no reports predict the complete pair of experiments. Ask whether receipt 2 at 12 has company (x), whether receipt 8 at 17 has company (y), and whether the intake containing receipt 11 at 13 includes both 2 and 14 (z). The closing issues already belong to the causal past by W's tenth receipt. The two archives agree on every free release word for all 152 programs.

| xyz | Bids | Other payers on the free copy, at 22 then 28 | W after three |
|---|---|---|---|
| 000 | 10 | Nobody, nobody | 00 |
| 010 | 3, 6 | Nobody, nobody | 01 |
| 011 | 23 | Nobody, 15 | 01 |
| 100 | 16, 19, 29, 30, 34 | 13, 15 | 10 |
| 110 | 7, 20 | Nobody, nobody | 11 |
| 111 | 14 | Nobody, 15 | 11 |

The six rows give different joint answers even at fixed n, t and priority. Any exact report predicting both from the common free word at W needs six values, hence three binary questions in the worst case. Each of x, y and z is necessary in this reader.

**Can W learn all six from its own contacts on the second copy?** Yes. Let f be zero for ordinary priority and one for reversed. W reads x and y from the two grouping answers after the grant. If y is zero, z is zero. Otherwise ask about one signed contact at W counted from release.

* For 01, z equals one if W receives from 22 at contact $2t+24+f$ and zero otherwise.
* For 11, z equals zero if W receives from 22 at contact $2n-16+f$ and one otherwise.

The worst stopping contact $2n-16+f$ is exact for each setting. Bids 7 and 14 agree at W through the preceding contact and give different free reports at 28. With just one additional unit at the same date even W's complete word agrees on 3 and 23. With two it agrees on 7 and 16. Three is therefore the smallest successful single grant among these trials. This identifies the report of a matched free copy. It does not assume the intervention leaves the payers unchanged on the treated copy.

## Scope and replay

The original archive supplies three bids. The other 35 give 140 new programs across two sizes and two priorities. The acquisition runs each twice and stores one copy after checking that traversals agree. The reader reproduces all 38 words from the opening and payment rule on every program. Repeats and changes of traversal are consistency checks, not independent statistical trials.

The signal at W recurs after a single release. Its entire signed word can leave the relation between its two receivers unresolved. Earlier payer comparisons resolve that ambiguity on the stated domain. This does not identify a material oscillator, physical frequency or rest energy.

Run `python3 -IBS control.py` here. With the reference dependencies, `python3 -IB acquire_control.py` replays the new native records. The decompressed SHA-256 is `c30daf8ce48254feb151dd9dfcce80d06944b13c1beb39015fffdc445532db67`.
