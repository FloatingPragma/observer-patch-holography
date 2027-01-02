# Two local readings recover both totals without a menu of grants

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** At observer 3 read the two latest endpoint counts delivered by payments. Take the reading after four identical complete blocks and again after six. **Half the change in each component gives the exact receipts per block at the corresponding endpoint, 19 or 40.** Observer 3 needs neither grant amounts nor a lookup table of alternatives. No extra grant is needed.

This holds for every fixed nonzero vector of nonnegative integer grants on these eight stations, with a sufficiently long block as specified below. Six blocks suffice. No optimality of six is claimed. The [early reading at receipt 28](SEVEN.md) works much sooner on seven specified preparations. An eighth control here defeats that early rule.

[Local readings and all eight books](six_cuts.json.gz) · [Native acquisition](acquire_fronts.py) · [Exact replay and integer proof](six_cuts.py) · [Test of the endpoint clock ratios](FRINGE.md)

## What must repeat

Use first clearance, command, shift and route zero, thresholds 113 and 118. Fix the priority. At each purchase admit the grants together, then clear under ordinary service with no reset. A block consists of a fixed number of consecutive purchases, starting and ending with the opening stock and next doors. Take the same block size throughout. Its boundaries must be identifiable at 3. In the seven trials the next 520-unit grant identifies the next purchase. For an observer without local grants the matched boundaries can be supplied by the protocol. Neither the boundaries nor the two readings assign an elapsed duration to a purchase.

Let $K_j$ denote the committed pair at 3 at the end of block j, in order 19, 40. Each component is updated by a maximum with the count carried by each arriving payment. It is a local record. Define $N=(L,R)$ as the vector of the two receipt totals in one block.

**A block always exists.** With grants G per purchase, write $P_{vi}$ for the number of doors at v paying i. On a complete block of n purchases, t counts full turns of the three doors at each site. The [balance equations](CYCLES.md#why-104-works) give

```math
(3I-P^\mathsf{T})t=nG.
```

The [reader](six_cuts.py) inverts this eight by eight matrix over the rationals, checks every entry by multiplication, verifies strict positivity of the inverse and finds the least common denominator **1040**. Thus 1040 purchases suffice for any fixed grant vector. Use a shorter n whenever the solution has integer entries. In the native comparisons below n is one.

To see that the proposed positive integer turns occur, no station can first exceed its quota of issues. It has only its admitted grants and at most the incoming payments in the proposed totals. If any issues were still missing at final clearance, the remaining incoming and outgoing counts would balance at each station. No missing issue could then go to collection. The last prescribed door of every station still owing an issue must point to another such station. The [last doors](CYCLES.md#why-104-works) form a forest ending at collection, a contradiction. This uses fixed cycling doors, unit transfers and complete clearance. The quotas and endpoint totals are independent of which side starts the block. The calculation is in exact integers for finite blocks with adequate recording capacity.

**What repeats even when journals grow.** At a block boundary the next active side has only two values. For the fixed protocol its successor is a deterministic function f of that side. Receipt marks and past tape lengths do not select payments in [the ordinary service](../../../service.c). Every map of two elements satisfies $f^3=f$. Hence the service pattern of block j repeats at $j+2$ for all $j\ge2$. This is a proof about the order of transfers. No observer reads the service index as a clock.

**Why old news cannot obscure the comparison.** Every block uses every door at least once by positivity. At its start each endpoint knows its own latest count, which bounds that component everywhere. Within three blocks that value or something newer reaches 3 along $19\to8\to3$ or $40\to23\to10\to3$, allowing a whole block per edge. Consequently by the end of three blocks the latest pair is determined entirely by the two starting endpoint counts and the transfers and new receipts in those three blocks. Earlier values elsewhere cannot increase the answer.

Compare blocks 2 through 4 with 4 through 6. They have identical transfer patterns. Each starting endpoint count and each new endpoint stamp in the second window exceeds its counterpart by twice that endpoint's total per block. Maxima commute with this translation. Therefore

```math
K_6-K_4=2N .
```

Once recorded, this identifies the endpoint receipts in the next unchanged block as well. The same proof works at 10 with the paths reflected. Changes of funding, priority or service that destroy the repeated patterns require a fresh test.

## Recovering the ratio when the boundaries are unknown

The [launch and fringe predictions](FRINGE.md) use the ratio L/R. This can be determined **without any purchase cuts** after repeated funding starts. Assume a known upper bound B on issues by 3 per complete block. Record the latest delivered pair locally at each issue. This requires the two counts carried by the protocol. The signed book alone cannot do it in general.

Ignore the first 4B issues, then take 4B + 1 consecutive pairs. Form the 4B successive differences. Find the shortest period q of that finite word, allowing the last repeat to be incomplete. Add the first q differences componentwise. The ratio of these sums is L/R.

To prove this, let m be the actual number of issues at 3 per block. The discarded issues carry the reader at least to the end of block four, even if sampling began between boundaries. Thereafter two blocks shift the local issue index by $p=2m$ and translate the pair by $2N$. This holds already at each issue, by the same argument with three preceding complete blocks and the matched partial block up to that issue. The difference sequence has period p, with $p\le 2B$. Hence $q\le p$. Comparing the first p differences with their shifts by q uses at most $p+q\le4B$ entries. By p-periodicity this proves q-periodicity of the whole remaining sequence. Sum over pq steps in both ways. The sum over q steps times p equals $2qN$, which proves the ratio.

At total grant 1040 and full turns on each purchase, the largest entry in row 3 of the inverse is $483/1040$. Hence one may use B = 1449, or 11,593 issues in all. For a longer block multiply that B by its number of purchases. The general bound scales with a known upper bound on total funding per block. No optimum on sample length is claimed.

In contrast, the seven preparations give 3 identical signed books on their first three purchases. Every full signed purchase after the first repeats two purchases later. This follows from the two possible starting sides and the complete returns, without any assumption about the carried counts. Thus even unlimited signed histories in this experiment, with or without cuts, cannot distinguish all three ratios. This exclusion is for the ordinary repeated funding at 3 before any [additional reply](MINIMAL.md).

## Where the early prediction fails

In the [seven-row order](SEVEN_PLAN.md), compare row 1 with the control below. The short prefix was selected by reduced service before taking the native readings. The first 100 signed postings at 3 agree, including the paths of its receipts. Both see 520 at the start.

| Grants at 3, 10, 8, 21, 38, 23 | Pair at 28 receipts | Pair at 40 receipts | L | R |
|---|---|---|---:|---:|
| 520, 400, 97, 0, 0, 23 | 132, 135 | 138, 138 | 198 | 150 |
| 520, 381, 96, 6, 3, 34 | 132, 135 | 138, 141 | 198 | 153 |

Even the full sequence of committed pairs agrees through 38 receipts. At 40 the second component separates them. Adding 15 at receipt 28 on the new control would miss three receipts. The early failure is about the stated information. The complete signed books on these two preparations need not coincide.

The two later readings recover both totals on all **thirteen** preparations, the seven grants, this control and the [five transfers](WIDE.md). The acquisition retains six purchases on each, at both priorities, with reversed traversal reproduced. The reader compares the repeated purchases against the existing archives and replays the control. For the comparison with cuts suppressed, the reader replays six native purchases, continues the proved recurrence and removes all boundaries. It checks the resulting ratios at two starting offsets, zero and 37 local issues. These longer samples are derived continuations. The general proof uses exact balances and the delivery paths. It does not rely on extrapolating from thirteen examples.

This closes a shared comparison of counts. The [fringe test](FRINGE.md) also requires a physical rate ratio, independent motions and a coherent detector. Those do not follow from a difference of delivered counts.

Run **python3 -IBS six_cuts.py** here. In the project environment **python -B acquire_fronts.py --six_cuts** repeats the acquisition.
