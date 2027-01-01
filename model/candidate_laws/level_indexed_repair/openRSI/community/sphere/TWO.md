# Reading a full two-buyer experiment without clearance labels

**2a and 2b · Complete Level 0 · [Prediction and minimum length](LOCAL.md) · [Local streams](local.gz) · [Direct check](two.gz) · [Reader](two.py) · [Native acquisition](two_native.py)**

On 77,760 matched positions, observers 32 and 33 each report the collector door 42,864 times and report it together **23,104** times. The two average work responses predict the joint reading exactly. We ran the whole experiment twice from the same ordinary opening, once for each response. Each observer uses the order of issues, receipts and grants on its own book. There is no duration per entry.

The observers can recover every comparison from the workers' local books if they know the grant order. When that order is withheld, even all 38 local books can leave the joint reading at a particular position ambiguous. Eight additional pairwise order facts suffice to identify the actual order in the first run and thirteen in the other. This counts certificates for the two recorded orders. It is a different question from finding an unknown order by asking questions, or recovering a particular aggregate.

## The purchases and predictions

Take the [stock-four opening](README.md#the-prediction-being-tested), seed 2027010100, placement 1, after clearance. In the first run give 6,480 successive single grants to 32, waiting for clearance each time. Then give one to 33 and start the next block. Use twelve blocks, with no further grant after the last. In the second run exchange 32 and 33 and reverse the service traversal. Each run has 77,771 purchases. Sample the last doors just before each primary grant and count issues during that purchase. The eleven intervening grants move between blocks. No copy or reset is used within a run.

One block of 6,480 grants restores all last doors. Number the blocks $b=0,\ldots,11$ and the positions $k=0,\ldots,6479$. The first run visits $k e_{32}+b e_{33}$ relative to the opening, with $e_i$ denoting a one-unit purchase. Since $12e_{32}=5172e_{33}$ and $12e_{33}=5172e_{32}$, the same pattern occurs on the second run at

$$
b'=k\bmod12,\qquad k'=(b+5172\lfloor k/12\rfloor)\bmod6480.
$$

The [grant relations and length proof](LOCAL.md#purchase-lists-that-attain-the-claims) make this a bijection. It matches the full last-door patterns and the response to a new unit from a settled bank. No equality of previous journals or elapsed times is assumed. All 77,760 matched pairs of numbered reports agree.

| Grants counted | Issues at 32 | Issues at 33 |
|---|---:|---:|
| 77,760 at 32 | 128,592 | 19,152 |
| 77,760 at 33 | 19,152 | 128,592 |

Dividing each count by three times the sample size gives $893/1620$ on the diagonal and $133/1620$ off it. The determinant predicts $361/1215$ for both collector reports. The table below has rows for the door at 32 and columns for the door at 33. Door 1 is the collector at both workers.

| 32 \ 33 | 0 | 1 | 2 |
|---|---:|---:|---:|
| 0 | 3,825 | 9,892 | 3,734 |
| 1 | 9,940 | **23,104** | 9,820 |
| 2 | 3,803 | 9,868 | 3,774 |

**Two controls.** The uniform prediction for door 0 at both workers is 3,784 on this sample size. The observed 3,825 excludes that stronger claim on these two runs. Also keep just one block of the first run and take its matched responses from the second. The covariance identity fails on each of the twelve blocks. In block zero the marginal counts are 3,572 and 3,587 with 1,936 joint marks. The cross counts are 1,596 and 1,568. For example $9(6480\cdot1936-3572\cdot3587)\ne-1596\cdot1568$. Every single block gets the first marginal and the first cross count right. The eleven additional blocks matter.

## What the workers can match

Start with the last doors at the first cleared opening. Keep the local sequence of incoming payments by sender, outgoing payments by door and admission of a grant at its own buyer. Erase all later clearance labels. The one-unit protocol is supplied. Each local grant or receipt must now be followed at that worker by a single outgoing payment. Match a payment to another worker with the corresponding receipt by its ordinal on the directed contact. Repeating this step traces each grant to an issue through a collector door. No collector records are needed.

These matches fix the path of every locally numbered grant before the global order is known. On these books the reader verifies a proposed order by consuming all entries exactly once using these matches. At a worker touched by two paths all entries of the first precede those of the second. Hence a common worker fixes their relative order. Conversely adjacent paths with disjoint sets of workers can be exchanged. Each sees the same local entries and each worker has the same last door after both purchases. The collector is terminal and supplies no ordering record here.

**A direct test of the ambiguity.** In the first run, exchange grants 6,481 and 6,482 counting from one, at 33 and 32 respectively. The native rerun produces identical local streams including the grant entries. The last doors immediately between those grants change from $(1,1)$ to $(0,0)$. All numbered doors before and after the two purchases agree. Knowing which grant came first settles that particular comparison. The actual order of the grants is a fact supplied by the controlled protocol. Neither the order of local clocks across disjoint paths nor a global clock is inferred.

## The smallest number of pairwise order facts for these runs

All primary grants are already ordered at their buyer, and so are the eleven grants at the other buyer. For each of those eleven paths, find the last preceding primary path and the first following one sharing a worker with it. The path can be inserted at every position between those bounds, by exchanging it with disjoint paths. The eleven allowed ranges are disjoint and ordered. Therefore every combination is possible and the numbers of positions multiply.

| Primary | Choices for each of the eleven grants | Compatible orders |
|---|---|---:|
| 32 | 6, 1, 1, 2, 14, 4, 1, 2, 1, 1, 2 | 2,688 |
| 33 | 2, 9, 1, 5, 2, 1, 2, 6, 5, 2, 7 | 151,200 |

A pairwise order fact compares two identified grant events. To certify the actual order, give each adjacent comparison still missing after the local matches. No smaller set of pairwise order facts can work. Exchanging either adjacent disjoint pair alone preserves every other pairwise comparison. Conversely, the full list of adjacent comparisons fixes the order by transitivity. In the recorded order, the following one-based numbers identify the earlier grant of each required pair. Each event can equivalently be named by buyer and local grant ordinal using the block schedule.

* Primary 32 needs eight, at 6480, 6481, 25923, 32404, 32405, 38886, 51848 and 71290.
* Primary 33 needs thirteen, at 6481, 12961, 12962, 25923, 32404, 45366, 51847, 51848, 58328, 58329, 64810, 71290 and 71291.

The numbered comparisons refer to the two particular histories. The local matches do not predict their answers in an experiment with unknown funding order. For a new reading the one-unit protocol, initial cut and relevant ordering facts must be established again.

## Replay

Run `python3 -IBS two.py`. The reader checks the initial reports against [the cold archive](books.gz), traces both runs and the swapped pair, then compares to the direct readings. Run `python3 -IB two_native.py` with NumPy and a C compiler to repeat all three native histories.

In `local.gz` the primary-32 run precedes the primary-33 run. For each worker 0 through 37 read its initial last door in one byte, a four-byte little-endian length and that many entries. Values 0 to 2 are issues by door, 3 plus a worker number is a receipt from that worker, and 41 is a local grant. The separate `two.gz` has four bytes per purchase, the last doors at 32 and 33 before funding followed by their respective issue counts. It includes the intervening purchases. These archives keep the stated readings only.
