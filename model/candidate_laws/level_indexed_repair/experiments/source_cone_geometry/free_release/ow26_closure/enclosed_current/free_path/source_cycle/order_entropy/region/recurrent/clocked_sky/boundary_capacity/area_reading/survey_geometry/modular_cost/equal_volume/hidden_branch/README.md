# Same six work distances, different joint readings

**2a and 2b · Level 2 · OPH-15 and OW-26.** Observer 0 pays 7
5,640 times and receives 2,520 replies in each opening. All six
work distances among 0, 7, 33 and 65 agree. Yet the last doors
recorded by 7 and 0 have **0.002048011477 more nats** of joint
entropy in B. One number in 7’s own journal predicts the difference.
This tests the scope of the [leaf result](../GAIN.md) when 7 has
two additional working neighbours.

[Discovery plan](PLAN.md) · [Signed books](books.json.gz) ·
[Independent reader](read.py) · [Native replay](acquire.py) ·
[Sharp entropy bounds and all legal phases](LIMITS.md)

## How 0 and 7 make the comparison

These are follow-up runs of the reference service on two induced
16-home trees selected by a rational identity and an exploratory
rotor walk. Use seed 1477, ordinary inlet priority and both service
traversals. Keep 0 joined to 7, 33 and 65. Keep 33–96 and 65–128.
Hang two branches at 7 and two at 128.

| Parent | A | B |
|---|---|---|
| 7 | Leaf 2 and fork 4 with leaves 67, 29 | Chains 2–25–12 and 4–29–18 |
| 128 | Chains 97–32–1 and 135–132–99 | Leaf 97 and fork 135 with leaves 130, 132 |

The laboratory supplies the trees, collector 640 at omitted exits,
one unit per home, the plus label and 10,800 additional units at 7.
Clear all payments. Fork the same clearing for two purchases.

**Survey.** Spend 10,076 units at 0. Every home completes whole turns.
On each of its three doors 0 pays 5,640 times. In its own journal
it counts 2,520, 2,115 and 2,209 receipts from 7, 33 and 65. Thus
the passive reply fractions are $p=(21/47,3/8,47/120)$ in both.
A leaf and a fork give the same sum as two chains,
$1/3+3/7=8/21+8/21$. The recursion $p_i=1/(3-\sum p_{child})$
hides this split at both parents.

For a complete-turn purchase at $h$ write $g_i$ for payments per
door at $i$ divided by the purchase size. By
[branch elimination](../../MIXED.md#why-the-same-readings-determine-an-entropy-cost),

$$
g_0=\frac{\mathbf1_{h=0}+\sum_j p_j\mathbf1_{h=j}}{3-\sum_jp_j},
\qquad g_i=p_i(g_0+\mathbf1_{h=i}),\quad i,j\in\{7,33,65\}.
$$

Therefore both surveys imply the same response matrix $G_{ih}=g_i$
and squared work distances $G_{ii}+G_{jj}-2G_{ij}$. In order 0–7,
0–33, 0–65, 7–33, 7–65, 33–65 these are
$(49824,47853,48269,66477,67725,61812)/80608$. The independent
purchase below checks the column for 7. Columns 33 and 65 follow
by the complete-turn implication.

**Extra reading.** Count how many payments to 2 return to 7.
The other fraction follows from $p_4=3-1/p_7-p_2$. The receipts
from 4 provide a check. Each row uses only 7’s own book.

| Purchase | Payments per child | Returns from 2, 4 in A | Returns from 2, 4 in B |
|---|---:|---:|---:|
| Survey at 0 | 2,520 | 840, 1,080 | 960, 960 |
| Serial at 7 | 5,628 | 1,876, 2,412 | 2,144, 2,144 |

**Test.** On the second copy admit 10,076 single grants to 7,
clearing after each. Take the last issued doors of 7 and 0 before
each grant. Give each such entrance equal weight. This sample
completes one cycle of last doors. A prefix one grant short fails
the whole-turn check.

The observers can compare using just their two books. Observer 7
knows the number of payments to 0 before each grant. Observer 0
locates the matching intake and reads through to its last issue
before the next intake from 7, or the end. Disconnecting 7 from
0 separates the tree and each grant clears. All local activity
caused by that visit therefore finishes before the next grant.
Before the first visit use 0’s last issue at the clearing. The
two-book counts agree exactly with the replay of all sixteen
journals. Admission numbers label trials on 7’s book. They supply
no common elapsed time.

## What the extra reading predicts

Multiply row weights $(1,1-p_2,1-p_4)$ by column weights
$(1,1-p_{33},1-p_{65})$. Exclude the mutual pair and normalize
to 10,076. The legal completion weights predict these counts,
verified on the separate serial copy.

| 7’s last door | 0 to 7 | 0 to 33 | 0 to 65 |
|---|---:|---:|---:|
| To 0, both | 0 | 1,575 | 1,533 |
| To 2, A | 1,680 | 1,050 | 1,022 |
| To 4, A | 1,440 | 900 | 876 |
| To 2, B | 1,560 | 975 | 949 |
| To 4, B | 1,560 | 975 | 949 |

Substituting A’s split in B preserves the work distances and each
column total while missing all six child counts. B averages two
unequal rows entry by entry. Strict concavity of Shannon entropy
gives the sign without rounding. All counts are exact on this
sample. The result concerns the recorded pair and the specified
work ruler. Identifying proper area, stress or a gravitational
response would require further measurements.

Run `python3 -IBS read.py` here for the standard-library replay
and `python3 -B acquire.py` with the native service to compare both
traversals byte for byte. The archive stores the two openings,
signed journals for both purchases and the grant positions on 7’s
book. SHA-256 of the decompressed JSON is
`de430a3e5178e9328e88ae0a90f33b50f1535bc1cdfce8e288d1083fb1e2d7cc`.
