# When can X give every entrance positive weight?

**2a and 2b · [Exact construction](local_rule.py) · [Native books](four_cycles.gz) · [Preparation and receipt test](README.md) · [Pooling whole cycles](WEIGHTS.md)**

From **156 receipts**, X can decide whether positive weights on a *single* 865-entrance cycle can give both centres equal frequencies for every available payee given their three neighbours’ last doors. This is possible on 108 of the 126 cycles on each placement. On the other 18 it is impossible even with all twelve books.

If some entrances can have weight zero, one rule on X’s receipts works on all 126 cycles per placement. It gives both equal-frequency tests and all fourteen contact counts of the [work survey](../../../experiments/tidal_shape/reply_area/three/README.md#which-events-can-be-compared). Yet three neighbours of Y can distinguish it from uniform sampling of rooted openings. The construction supplies the selection rule. The ordinary drive gives no reason to use these weights.

## What X can do

Use the [twelve-worker chart](README.md) and a cleared start with one resident per worker and rooted last doors. X, A and Y are positions 0, 1 and 3. Admit single units at A, clearing each before the next. At each entrance compare reports immediately before the grant. The weight depends only on the placement and the preceding 156 receipt bits at X, one for A and zero otherwise. There is no grant index, initial phase or preparation code in the lookup.

Use the cycle as a circular record. A block crossing its boundary carries one weight on both pieces, using the preceding cycle for history. The exclusion below concerns one such cycle. Pooling whole cycles can restore the frequencies.

When X writes nothing, its weight stays unchanged. X can recover the multiplicities retrospectively. A trip into X ends after an issue exactly when X’s next receipt comes from A. Within a trip any return from another branch must come from that branch. A has one door to X and two to collection. If X last paid A, A used the first collector door after paying X. Two entrances remain through A’s next payment to X. Otherwise there are three. Thus X can group the 865 readings into 342 blocks from its own book with one receipt of look-ahead. It cannot date each silent entrance that way. The actual check of the neighbour reports uses the joined books and the registered cuts.

## A check X can make without the other books

Call a receipt from anyone except A a zero. At each entrance ask whether X’s last two receipts were both zero. **Every local weighting meeting X’s equal-menu condition, pair sum and triple count must change this frequency.** This holds independently of the construction below.

The last two receipts are both zero exactly when X last paid A and both passive neighbours last paid X. Indeed X cycles through its three doors. A passive branch can return only in response to X’s most recent payment there, and any intervening new trip starts with a receipt from A. Each double return gives two entrances. In the 483 pairs on X’s own book, X issues 161 times to each branch, with 69 returns from 2 and 72 from Y. The number of double returns ranges from 28 to 34. Independent returns in the same turn would give $69\times72/161=216/7$.

To prove the required frequency, normalize to 865 entrances. Group neighbour triples by the set of neighbours pointing to X. Equal frequencies given the triple imply equality for the available choices within each set. Let $q$ be the count per payee when none points in, $a_i$ the count per available payee when only $i$ points in and $b_j$ the count when $j$ is the only available payee. The target triple count and pair sum give
$$
\sum b_j=141,\qquad 2\sum a_i+3\sum b_j=5893/7,\qquad
3q+2\sum a_i+\sum b_j=865.
$$
Thus $q=712/7$ and $\sum a_i=1466/7$. In a block where X last paid a passive branch, A points in once and away twice, with unchanged X word. Therefore $2a_A=q$, $2b_2=a_Y$ and $2b_Y=a_2$. It follows that $b_A=432/7$. This is precisely the count of entrances with two zeros. It differs from every even count $56,58,\ldots,68$ observed on the two placements.

With the individual work pair counts there is an even shorter check. The marked pair A and $i$ occurs $a_A+a_i+141$ times. Hence $a_2=534/7$ and $a_Y=576/7$. If X last paid $j$, its last receipt was zero exactly when the preceding outlet in cyclic order is passive and last paid X. On Level 2 the order is $2,A,Y$. The count is $a_2+b_A+a_Y+b_2=1830/7$. On bounded 202 the order is $2,Y,A$, giving $a_Y+b_A+a_2+b_Y=1809/7$. The native counts are $252,255,\ldots,270$ and $249,252,\ldots,267$ respectively. Even preserving this one receipt bit’s entrance frequency excludes the full match. A rule that changes weight during silent entrances is outside this proof.

## The missing choice

Use the neighbour order 6, 8, X at Y. Ask whether their last payments were **6 to 7, 8 to 9 and X to 2**. No neighbour points in. All three choices at Y are available. On 18 cycles this question is answered yes 9 to 21 times, but one choice never occurs. Equality then forces zero weight on the entire triple. On the other 108 cycles every allowed choice occurs for every triple at both centres. The positive construction below proves sufficiency on this instrument.

The 156-bit test works at any receipt phase. All 27,048 words per placement have an unambiguous verdict. Even 155 full signed pairs can fail. Here are [native examples](README.md#native-check-and-shorter-windows), with preparation and zero-based offset in cycle two. The counts give Y’s payees 6, 8, X at the indicated triple, before weighting.

| Placement | First opening and offset | Counts | Second opening and offset | Counts |
|---|---|---|---|---|
| Level 2 | 3,1,2,100 | 9,12,6 | 4,1,0,100 | 0,6,6 |
| Bounded 202 | 3,2,2,295 | 9,9,3 | 4,2,0,295 | 6,0,6 |

## A prediction missed by the work counts

Count the 108,990 rooted openings equally and divide the table by nine. This gives the reference counts per 12,110 readings. For the rule allowing zero weights, leave X’s full table unchanged. In Y’s table use the eight neighbour triples formed by the following alternatives.

| Neighbour | First payee | Second payee |
|---|---|---|
| X | A | 2 |
| 6 | 7 | collector |
| 8 | 9 | collector |

For **each** choice of Y add 96 for an even number of second payees and subtract 96 for an odd number. The missing triple drops from 96 to zero for each choice. Every modified triple has the same three choices available, so equality and the distribution of marked contacts survive. Summing over any one of the three neighbours cancels the change. Thus even Y together with any two neighbours sees the same table. Comparing the three neighbours gives **0 versus 288/12,110** for the missing triple. The total variation distance between the two full Y distributions is $1152/12110$.

## Why the local weights exist

Group cycles by their sets of X words at the cuts. There are 56 disjoint sets of 342 words. For each word the last payees of X, Y, 6 and 8 agree across all compatible cycles. For position 2 retain the list of its possible reports, one per cycle in this group. Its report is constant within a block. A’s last door takes each available value once there, distinguishing its two collector doors.

Fix the payees of X and Y. Each word joins a row, its list for position 2, to a column, the pair of reports at 6 and 8. Use the numbers of rooted exterior completions on the three branches.

| Worker | Payees in order | Completions |
|---|---|---|
| 2 | X, 4, 5 | 9, 6, 6 |
| 6 | Y, 7, collector | 3, 2, 3 |
| 8 | Y, 9, collector | 21, 12, 21 |

These follow by excluding mutual payments, starting at the leaves. At 2 the two children give nine choices, reduced to six if one must avoid 2. At 8 the subtree at 9 gives $9+6+6$ choices, reduced to twelve if 9 must avoid 8. Delete choices pointing back to a paying parent. For the lists at 2 give mass nine to the common inward list. Divide twelve evenly among the other two or four lists before exclusions. The reader checks that each cycle sees the stated three masses. Multiply the two branch counts for each column.

Write $r_i,c_j$ for the retained masses. Demand row totals $r_i\sum_j c_j/9$ and column totals $c_j\sum_i r_i/9$. These are per word block before counting A’s alternatives. They give the two complete reference tables. For the modified table adjust the affected columns by the signed 96 divided by the block size, two or three. Reserve one unit for every word in a positive column and send the remaining row amounts to columns along the available edges by integral flow. The reader constructs and verifies every allocation. The same word receives the same weight in every compatible cycle. The separate positive rule uses the unmodified totals on the 108 qualifying cycles.

## Which conditions predict the counts?

The construction uses exterior completion counts and a chosen redistribution. It therefore builds in the contact frequencies through stronger constraints. It does not fit an area coefficient or an entropy value. A weaker test gives the same prediction without requiring the full exterior tables.

At either centre write $p_j$ for its chance of last paying neighbour $j$. For each $i\ne j$, require that conditional on paying $j$, neighbour $i$ points back to the centre with its independently [calibrated passive return ratio](../../../experiments/tidal_shape/reply_area/three/TRANSFER.md). In chart order the ratios $r_i$ are $(1/3,3/7,72/161)$ and $(3/8,7/18,21/47)$. Also test independence of the other two inward indicators for one designated payee. This link from work to frequencies is an additional hypothesis.

Indeed, under conditional uniformity let $q$ be the common joint probability of each payee with no neighbour pointing in. For distinct $i,j,k$ the probability of paying $j$ with only $i$ pointing in is $p_j(1-r_k)-q$. Equality with the corresponding expression for paying $k$ gives $p_j=(1-r_j)/\sum_l(1-r_l)$. The one independence test fixes $q=p_j(1-r_i)(1-r_k)$, now the same for all three payees. Two binary margins and the probability of neither determine each conditional pair. This fixes every contact count and hence the [conditional entropy and work surface](WEIGHTS.md). Both tables pass this weaker test.

## Reproduction and scope

Run `python3 -IBS local_rule.py`. The reader builds the weights from the chart, verifies both archive digests and checks all 108,990 cuts on the second native cycles per placement. It uses the first cycle for history and one later receipt for grouping. All comparisons are exact. The repeats give no independent statistical samples.

The weights are integer multiplicities summing to 12,110 per cycle, the least common denominator of the fourteen frequencies. They do not represent 12,110 new observations. The modified rule drops 9 to 33 cuts per cycle and assigns up to 187 units to one cut. Its total variation distance from equal weights on the original 865 cuts ranges from $4708/12110$ to $6876/12110$ across the two placements. An observed selection mechanism, a proper-area calibration and gravitational response remain open.
