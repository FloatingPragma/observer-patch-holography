# A repeatable measurement with 2,080 answers

**2a and 2b · Bounded Level 202, opening 1486.** After clearance, eight observers can recover one of **2,080 messages** from a fixed measurement. Eleven grants split among them suffice to write any message. Ten give 2,078 possibilities. If only 19, 40, 10 and 3 can write, the threshold is 34 grants. The joint measurement takes eight further grants and can be repeated. With a different protocol, 10 alone can learn the full answer in eight adaptive questions. Seven never suffice.

This is a finite consequence of the paid contacts and their three-door cycles. A [native comparison](../../experiments/tidal_shape/registration/sky/VOLTAGE.md) at 10 tests one component on two nearby grant contrasts. The full alphabet is a prediction. Neither its dimension nor the number of grants assigns a physical work or voltage to a payment.

## What 10 actually records

Use the [288 two-reading preparations][panel] and the [archived continuations][data]. Change the split command c in each matched pair. The positive arm is $a=c$. Extend through clearance, add 102 or 103 units to the prepared side, 10 on the positive arm and 3 on the other, then clear. The total contrasts D are 103 and 104 because the original admissions already differ by one. On separate continuations grant 26 at 40 or 26 at 19.

From this last admission, 10 counts **its own new receipts through the first issue to 3**. The table holds for both choices of sponsor, across all 144 pairs.

| Contrast | Positive | Negative |
|---|---:|---:|
| 103 | 1 | 3 |
| 104 | 1 | 1 |

This gives a separate local work prediction. Instead of the last sponsor grant, hold the other sites silent and fund 10 one issue at a time until it pays 3. Its exact bill in grants must equal the same table. It starts with one reserved unit and every issue turns the door once. The archived 26-unit probe measures the receipt counts. The isolated bill is inferred. No constant conversion of receipts to elapsed time is used.

## Write and read

Fix the initial cleared preparation. Keep the order of sites
$$
 (19,8,21,38,23,10,3,40).
$$
To write, choose the distribution of a fixed total of extra grants, settle, and withhold the grant list and old journals from the decoder. To read, give one unit per collector door, namely $(2,0,1,1,0,1,1,2)$. On each site's own book report the **numbered door on its first new issue**, distinguishing the two collector doors where present. Pool the eight reports. No reader waits to certify silence.

The last paid doors at clearance lead to collection. If a working site pays another on its last issue, that recipient must pay later to clear. A directed cycle is impossible. All sites issued in the initial histories. Following another grant, an unchanged last direction cannot belong to a new cycle containing a changed last direction, since any site receiving a new payment must issue again. The [complete-turn argument](../community/sphere/ORDER.md#why-the-two-orders-work) now applies. With the reading grants each site issues exactly three times. All stocks and next doors return to their starting values. The journals have grown. With grants as the only new inputs, the same balance proof gives the minimum cost among nonempty grant readings restoring every door. If a site issues zero, its neighbours must also issue zero. Otherwise every site makes at least one turn, sending at least eight units to collection.

## Predicting the eight answers from the source distribution

Assign the collector weight zero. On the eight observers use these two lists
$$
 A=(32,96,63,93,216,483,193,72),\qquad B=(1,1,0,1,1,1,0,1).
$$
Work modulo 1040 and 2 respectively. In each list three times the local number minus the sum on its three outgoing doors vanishes modulo the indicated number. A complete turn thus contributes zero to either sum when each payment is counted as payer weight minus recipient weight.

For a vector h of first reported doors, sum those differences over the numbered doors $0,\ldots,h_i-1$ at each site i. Call the resulting pair $C(h)$. Empty sums are zero. If g is the vector of write grants, the next reported vector $h'$ satisfies
$$
 C(h')=C(h)+(A\cdot g\bmod 1040,\ B\cdot g\bmod 2)
$$
in the product of the two residue groups. Indeed wraparound adds a complete turn. Net issues minus receipts equal local grants between cleared books. This proves the rule for any legal order.

The [reader](doors.py) enumerates the $3^8$ possible answers. Exactly 2,080 have preceding doors leading to collection, and the two sums are distinct on every one. Thus the formula determines all eight reports. Starting from $(0,0)$, add each allowed grant's pair to each current pair, retaining distinct results after each grant. For totals 1 through 11 the counts are
$$
 8,\ 36,\ 118,\ 309,\ 660,\ 1152,\ 1638,\ 1943,\ 2056,\ 2078,\ 2080.
$$
For writers 19, 40, 10, 3 alone, totals 33 and 34 give 2,079 and 2,080. Counts cannot decrease because adding a fixed grant translates the previous set. This proves both thresholds.

For a shift u from 3 to 10 and v from 19 to 40 the answer changes by $(290u+40v\bmod1040,\ u\bmod 2)$. Equivalence is exactly $u+36v=0\bmod104$. This follows by dividing the first congruence by ten and multiplying by 61 modulo 104. It already enforces even u. For example, four units at 10 with three at 19 and four at 3 with three at 40 must give identical answers. The receipt totals change by minus one at 10 and plus one at 3, with no other change. To check this, exhaust one turn at each funded site first. Both legal prefixes leave one surplus each at 8, 23, 10 and 3, identical next doors and three payments to collection. The remaining totals agree by [order independence](../../RULE.md#1--substrate-and-local-transition).

## Eight questions at 10 are necessary and sufficient

One observer can recover the full joint answer on **one copy**, without seeing any other book or resolving the two collector slots at 19 and 40. Allow an apparatus to add grants, wait for clearance and announce the probe. Each question returns only the destination of one observer's first issue on receiving a probe grant. The apparatus has no private input from the writer and follows the reported answers only. Neither elapsed waiting time nor any intervening journal goes to the decoder. Clearance is an operational condition for this protocol. A quiet local interval alone would not certify it.

**Lower bound.** Before the first answer every permitted block of extra grants translates the 2,080 pairs, hence permutes them. Counting the largest class of equal first doors in site order gives
$$
 816,\ 736,\ 966,\ 966,\ 736,\ 966,\ 966,\ 816.
$$
Even seven adaptive questions allowing any site cannot suffice. After one answer at least 736 candidates may remain, while the six other answers can distinguish at most $3^6=729$. Merging collector slots can only increase the largest class.

**Construction.** Let z be the original unknown pair. Keep a known cumulative offset c, initially zero. For each possible target offset t partition the surviving z by the first door at 10 corresponding to $z+t$. The three destinations at 10 are 23, the collector and 3. Pick a partition minimizing the largest part, breaking ties by maximizing the smallest. The replay uses offsets in the order produced by eleven successive grant choices in site order. Stop the search at the first perfectly balanced split up to rounding. Otherwise break remaining ties by lexicographic order of offset.

Spend eleven grants to add $t-c$ and clear. Give one grant to 10, read its first destination, retain that part and clear again. The new cumulative offset is $t+(483,1)$, including the probe. This accounts for the disturbance on the same copy. The replay follows each of the 2,080 initial answers through these operations in a legal serial order and verifies the predicted doors. It stops after six, seven and eight answers on 13, 1,459 and 608 inputs respectively. Eleven final grants implementing $-c$ restore the initial door report. Restoring a future response leaves the records already made intact.

## With only the receipt clock

The joint report loses information if sites send just the first **destination**, merging their two collector contacts where applicable. This gives 1,280 different reports. Reporting the first two destinations on the same full turn restores all 2,080.

Even destination labels can be dropped. Keep the eleven-grant shift and use **only the count of new receipts at 10 before its first new issue** after the following probe. Admit three units at 3 and one at 23 in one preparation at clearance. The two sites share a [service lane](../../RULE.md#1--substrate-and-local-transition) opposite 10. They alone have new surplus. In the first active service, 3 pays on all three doors and therefore sends one to 10. Site 23 sends to 10 precisely when its first door is number 1, counting from zero. All arrivals are booked before 10 can serve. Thus the count at 10 always terminates and is **one or two**. Splitting the admissions over different services could change the result. No duration is assigned to a visit.

Partition by this count in place of the first destination. Use the first most balanced split in the same search order. Update c with the target and the four probe units. The replay gives 288, 1,152 and 640 inputs taking ten, eleven and twelve answers respectively. The worst case is optimal since $2^{11}<2080$. The result needs no preparation labels, separate collector identities or repeated copies. It still uses controlled admissions and a clearance signal.

## Memory cost and the field control

Suppose only a memory of dimension d passes from the writer to a fixed quantum measurement, with no other preparation information or prior shared entanglement. The complete adaptive read at 10 also defines a fixed measurement on that initial memory, by summing the effects of all transcripts leading to each answer. Use one equiprobable preparation per answer. For effect $E_h$ and density matrix $\rho_h$ the probability of correct decoding is at most
$$
 \frac{1}{2080}\sum_h\operatorname{tr}(E_h\rho_h)
 \le \frac{1}{2080}\sum_h\operatorname{tr}E_h=\frac d{2080}.
$$
Certainty requires 2,080 dimensions in the total memory accessible to the protocol. Only the readout is localized at 10. Orthogonal labels attain it for this report experiment, including its repetitions. A classical memory with that many possibilities also suffices. This bound provides no evidence of coherence. With c possible classical side messages the same trace argument bounds success by $\min(1,cd/2080)$. For the decoding task alone assign distinct classical and orthogonal quantum labels to as many answers as fit. Unrestricted classical information can carry the entire report, as in the [earlier comparison with PC-005650](LEVELS.md). These eight sites do not implement the photonic instrument family asked for there.

**A test of persistence.** On a fixed cleared background, split 104 units between 10 and 3 with j units at 10 for $0\le j\le104$. Measure an independently calibrated signed work per test charge after each clearance on separate copies. If the static work difference between two sites depends only on the reported doors, then $V_{104}=V_0$. The sum of the 104 successive changes in V vanishes. A strictly positive lower bound on every change, or just a resolved endpoint difference, would exclude that source account. A transient response during the drive, an independently retained history or loading by the test can evade the conclusion. The [normal return implication](../clock/returns/APEX.md) still needs an independent field measurement and the stated geometry and balance premises.

Run **python3 -IBS doors.py** here. The reader checks the archive digests, opening adjustments, responses at 10, two clearing backgrounds and the finite tables. It separately checks the serial-order predictions on both backgrounds. No fresh release of the full write menu is claimed.

[panel]: ../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TWO_READINGS.md
[data]: ../../experiments/tidal_shape/registration/sky/drives.json.gz
