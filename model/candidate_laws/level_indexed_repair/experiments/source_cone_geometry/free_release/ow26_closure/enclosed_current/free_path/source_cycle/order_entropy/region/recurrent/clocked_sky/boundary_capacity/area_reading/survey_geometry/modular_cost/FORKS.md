# When a product of reply frequencies hides missing openings

**2a and 2b · A question from the OpenRSI team.** If the lower fork misses some openings, does the upper fork still hear a product of the two reply frequencies? Yes. Add just **96** to [the single-deposit tree](ENTRIES.md). At 0 both children reply on **3 of 21** turns, exactly the product frequency. At 33 both children reply on **zero or one of three** turns. The product there would require a third of a joint reply. A single release visits one third of the legal lists.

[Signed books](forks.json.gz) · [Replay](forks.py) · [Branch counting](../../../../../../../../../../../../../../../openRSI/community/TREES.md)

[Two late replies](LATE.md) let 2 recover the mixture weights without hearing either lower leaf directly.

## What the two observers count

Keep the Level 2 preparation of ENTRIES, including 10,800 extra units and the only plus mark at 12. At 33 the doors now read **96, 38, 0**. At 96 they read **X, X, 33**, with the same numbered collector X at 640. All other doors are unchanged. Each worker starts with one resident unit.

* At 0 take a turn from just after paying 7 through paying 7 again. The intervening issues pay 65 then 33.
* At 33 take a turn from just after paying 0 through paying 0 again. The intervening issues pay 96 then 38.

A reply means the next receipt comes from that child. A loss means it comes from the parent. Count complete comparisons only. Two replies on one turn can occur on different entries, with no claim of simultaneous dates. The observers read issue doors and receipt origins in their own signed books. They need no clock conversion.

## Why the longer trips still clear

Count alternating service visits for this proof. Every entry from 2 reaches 7. For an isolated entry, the longest continuation until payment back to 2 or collection uses eleven more visits. The replay checks all $3^6$ next-door choices. One such route visits 7, 0, 65, 0, 33, 96, 33, 38, 33, 0, 7.

Suppose launches at relative visits 0 and $h$ give the first overlap. Then $h$ is even and at most ten. All earlier trips cleared by $-1$. If 7 replied at $-1$, its next payment at 1 goes to X, so the trip already cleared. Otherwise 2 receives only from 25 from $-1$ through $h-1$, since this trip is still active. Both 25 and 2 clear their excess each visit, receiving at most two units since the preceding visit. Thus 25 issues at most twelve times on these at most six visits, paying 2 at most four times. Two launches through the same door require all four issues at 2. From $-2$ through $h-2$ it can therefore issue at most $2+4-1=5$ times, paying 25 at most twice. So 25 receives at most six from 12 and two from 2, issues at most eight times and pays 2 at most three times. This is a contradiction. The count includes whole visits and assigns zero to any missing earlier visits.

## Three different entry counts

At each entry compare the previous numbered issue at every home in that branch. No adjacent pair can have last paid each other at a cleared cut. With a fixed parent outside the branch these are the legal lists. The replay exhausts them and checks their cycles under a single incoming payment.

| Entry | Homes retained | Legal lists | Distinct lists per cycle | Payments to parent per cycle |
|---|---|---:|---:|---:|
| 0 to 33 | 33, 96, 38 | 21 | 7 | 3 |
| 7 to 0 | 0, 65, 33, 96, 38 | 141 | 47 | 21 |
| 2 to 7 | All six, including 7 | 360 | 120 | 47 |

For example, at a fork with two children of legal counts $T_1,T_2$ and parent-pointing counts $R_1,R_2$, there are $R=T_1T_2$ lists pointing up and $T=3R-R_1T_2-T_1R_2$ in total. An outlet has counts $(1,0)$ and a leaf $(3,1)$. One lower cycle visits seven of the 21 legal lists. One upper cycle pairs all seven lower positions with the three leaf positions at 65, since seven and three are coprime. Each upper turn issues three times and pays 7 once. The 21 upper turns cost $63-9-7=47$ entries from 7, subtracting the nine and seven replies. Across these turns, **both**, **65 only**, **33 only** and **neither** occur 3, 4, 6 and 8 times. At 7 one full cycle takes 47 turns to fund 47 upper entries. Those turns cost $3\cdot47-21=120$ entries from 2.

There is a direct mixture control. Take two cycles of an opening where the lower children never both reply in one turn, and one of an opening where they do. At the lower fork each child replies on three of nine turns and both on one of nine. The upper fork also passes. This weighted menu still misses **120 of 360** legal six-home lists. The weighting is a supplied comparison. The result is consistent with a test of every fork on one unmixed orbit.

## What 0 can tell about 33

On each turn at 0 keep only the reply bit from 33. In three lower turns the numbers of child replies are either $2,0,0$ or $1,1,0$ up to rotation. Between consecutive payments to 0 each child loss consumes one extra input to 33. Thus append one zero per loss and then a one. The cyclic words are **1001001** and **0101001**, respectively. Six consecutive bits identify which comparison 33 records. Five bits can agree, on **10010** and **01001**. The two lower cycles with distinct reply phases at the leaves give 0 exactly the same sequences of both children's answers up to rotation. These signed comparisons at 0 leave the relative phase of those leaves open.

## The missing comparison at 33

Keep the same three cycles, with any **entry-invariant** probability law. On the 360 distinct lists invariance makes the probability constant within each cycle. It leaves three cycle weights $w_0,w_1,w_2$ summing to one. A reading at 33 determines them.

Write $h_i$ for the numbered last issue at $i$. On the cleared cuts consider
$$
 d=h_{96}-h_{38}-\mathbf1_{\{h_{33}=0\}}\pmod 3 .
$$
Each payment by 33 to a leaf advances that leaf once. Paying 96 sets the indicator, paying 38 clears it, paying 0 leaves it clear. So $d$ is unchanged. Each value occurs and identifies one of the three cycles.

At the end of a turn of 33 the indicator vanishes. Both leaves have advanced once since the preceding turn. Each replies when its new number is 2. Thus after a reply from 96 the reply from 38 comes **in that turn, one turn later or two turns later**, according to $d$. This requires only 33's own book. For $s=0,1,2$, count the fraction $J_s$ of turns with a reply from 96 and a reply from 38 exactly $s$ turns later. Include the reply on the same turn for $s=0$.

$$
 J_s=w_s/3 .
$$

Indeed 96 replies once per three turns, and every cycle gives the same number of complete turns per entry period. The same-turn product $J_0=1/9$ only fixes $w_0$. Adding **one more comparison** $J_1=1/9$ forces all three weights to be $1/3$. Conversely those weights imply both products. This proves the full census criterion on this family, including mixtures. A single uninterrupted release stays on one cycle. A mixture of preparations remains an input.

## Which entropy does this fix?

Compare the last issues at 7 and 0 at each launch. For any allowed pair, count exterior completions within one cycle.

| Last recipient at 0 | Number of pairs | Completions per pair in each cycle | Across all cycles |
|---|---:|---:|---:|
| 7 | 2 | 21 | 63 |
| 33 | 3 | 12 | 36 |
| 65 | 3 | 14 | 42 |

The replay checks that even the joint last issues of 7, 0, 65 and 33 have the same distribution in all three cycles. The [return fraction test](ENTRIES.md#predicting-the-exterior-count-from-returns) gives $12/21=1-3/7$ and $14/21=1-1/3$. Both relative costs survive the missing records.

Let $n(x)$ be the single-cycle count for the inside pair $x$. Given $x$, the cycle still has weights $w$ and within it all $n(x)$ completions are equally likely. The three sets of completions are disjoint. Hence in nats
$$
 H(\mathrm{outside}\mid x)=\ln n(x)+H(w),\qquad
 H(\mathrm{all})=\ln120+H(w).
$$
Thus the error from counting all legal records with equal probability is **$\ln3-H(w)$** in either entropy. The two local counts at 33 give the entire correction. The maximum at $w=(1,1,1)/3$ is unique. This conclusion applies to the listed reports under entry invariance. The comparisons do not give a proper area, a free trajectory or a universal entropy law.

As an independent check, over 120 entries the counts of the three doors at 38 are $(54,33,33)$, $(33,54,33)$ and $(54,54,12)$ in order of $d$. The predicted means under equal sampling are **47, 47 and 26**. This last comparison uses 38's books matched to 7's entry cuts, whereas the lag comparison uses only 33's turns.

## The same comparison on the original four homes

On the [arm without 38](ENTRIES.md) the fork is at 0 itself. Use 65 in place of 96 and 33 in place of 38. Measure the lag in turns at 0 beginning after a payment to 7. In the signed banks at 1477, 1901 and 2026 the lags are 1, 2 and 0 respectively, at either priority. On the route $7\to0\to65\to0\to33$ the issue at 33 is therefore through door **1, 0 and 2** respectively. Its door advances once per turn and must be 2 when it replies, so the present number is $2-d$ modulo three. The reader compares this prediction with every such issue after receipt 60 at 0.

Take two periods of either 1477 or 1901 and one of 2026, as proposed by the OpenRSI team. Either way $J_0=1/9$. But $J_1$ is $2/9$ or zero. Among the chosen routes ending through the two collector doors of 33, the fraction through door 1 is $J_1/(1/3-J_0)$, here one or zero. Only 0's turn marks enter this prediction. One period of each of the three preparations gives both products, all 54 lists equally often and fraction $1/2$. This last mixture is supplied.

## Checks

The original ENTRIES seeds were supplemented by seed 2, chosen from the opening doors to include the aligned case. The first leaf to reply after a turn with neither reply distinguishes the other two cycles. Here A has lag 2, B has lag 1 and C has lag 0.

| Seed | Entries from 2 | Cycle | Both lower children reply per three turns |
|---|---:|---|---:|
| 1477 | 605 | B | 0 |
| 1901 | 604 | A | 0 |
| 2026 | 604 | A | 0 |
| 2 | 605 | C | 1 |

Use either inlet priority. The reader follows directed payments through the signed books, skips 120 entries, then checks three complete periods beginning at entry 121. It compares two successive groups of 21 turns at 0 to the corresponding lower cycle, checking every six-bit window. Each priority has one archive per seed. During acquisition the two traversals agreed byte for byte. These are observations of finite cycles. The six-bit test is a deduction checked on the same records.

Run `python3 -IBS forks.py` for the independent service and list checks or `python3 -IB forks.py --acquire` in the reference environment to compare the native books again.
