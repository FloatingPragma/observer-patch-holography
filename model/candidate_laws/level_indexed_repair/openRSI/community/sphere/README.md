# Can a grant predict two exit reports on a complete sphere?

**2a and 2b · Level 0 · [Reports and counts](books.gz) · [Exact reader](reports.py) · [Four witnesses on a running bank](ORDER.md)**

On the ordinary stock-four preparation, observers 32 and 33 report their collector doors together **more often** than the product of their separate frequencies. The proposed rule from their two mean responses predicts **less often**. The sign disagrees on nine of fifteen pairs in this finite experiment, including distinct homes. A [different measurement by four neighbours](ORDER.md#on-one-running-bank) predicts both hidden reports on every tested bank, without assuming a sampling distribution.

**How many of those buyers are needed for two reports?** Preserving the distribution under grants at [just the two exit workers](LOCAL.md) suffices for their collector bits. On [77,760 matched positions](TWO.md) the joint count predicted for 32 and 33 is exactly the observed 23,104. Distinguishing all three doors at both workers requires a stronger test.

**Which preparation gives the predicted covariance?** A [schedule with ten buyers](TEN.md) visits every allowed pattern once. Nine buyers leave a detectable parity unchanged.

## The prediction being tested

Use all 38 working registers at Level 0, placement 1. At the supplied clearance each worker holds one resident unit. At 32 through 37, door 1 goes to the collector. Let $X_i$ indicate that this was $i$’s last issue. On a copy give $i$ one extra unit and count the additional issues at $j$ through clearance. Let $C_{ij}$ be their mean over the same opening list. All counts use the named worker’s own book. At an unfunded worker they also equal additional receipts. No time per issue or receipt is assumed.

The [five-reader comparison](../mixtures/SELECTION.md) suggests the test
$$
\operatorname{Cov}(X_i,X_j)=-C_{ij}C_{ji}/9,\qquad i\ne j .
$$
An extra grant can be run after the original settlement by commutation of legal payments. Counts in the continuation are nonnegative. Thus even independent positive changes of the source and counter units leave the prediction nonpositive.

## What the six observers recorded

Take the equally weighted list of 32,768 consecutive seeds from 2027010100 through 2027042867. These are finite population covariances with divisor 32,768. A second list of the same size samples rooted trees with [Wilson’s loop-erased walks](https://rdlyons.pages.iu.edu/prbtree/book.pdf#page=123) on the same contacts, using the resulting last doors as a supplied control. The [reader](reports.py) prints both lists for all fifteen pairs.

| Pair | Cold joint count | Cold covariance | From cold counts | Walk covariance | Exact uniform covariance |
|---|---:|---:|---:|---:|---:|
| 32, 33 | 18,204 | +0.007143 | −0.008753 | −0.008864 | −0.006740 |
| 32, 34 | 18,046 | +0.000989 | −0.006569 | −0.005664 | −0.005812 |
| 32, 35 | 17,742 | −0.008334 | −0.018756 | −0.012494 | −0.011470 |

At 32 and 33 the individual counts are 24,256 and 24,276. The sums of additional issues at the opposite end are 9,033 and 9,364. The first pair uses opposite lanes of one triangle. The next two use different triangles. All 15 cold covariances exceed their predictions. All 15 control covariances are negative. The walk sample has finite sampling fluctuations. These signs are exact on the specified panels. They do not assert the sign of the covariance on all $3^{38}$ independently chosen initial hands.

## What makes the uniform calculation work?

A last-door pattern after settlement leads to collection everywhere. A last payment to a worker must be followed by an issue there, excluding cycles. Let $L$ have diagonal three and subtract one at each working neighbour. Write $G=L^{-1}$. The reader obtains $\det L=92\,876\,046\,336\,000$. This counts the allowed patterns. Expand each row as a sum of its three door rows $e_v-e_w$, using zero at the collector. Cyclic terms vanish and the other determinants are one by ordering from the exits.

A grant permutes the rooted patterns. Three grants at a worker act like one at each working neighbour, by serving a complete turn there first. Granting every collector contact once acts as identity by the [full-turn argument](ORDER.md#why-the-two-orders-work). Each boundary grant is therefore invertible. Invertibility propagates to every neighbour by the three-grant relation, since the operations commute on the finite table.

Under uniform weights each grant thus preserves the last-door distribution. At each worker the three mean outgoing counts coincide. Indeed the number of times one door is used minus the number of times the following door is used equals the change of an indicator of the current position on the three-door cycle. Its mean change is zero. Balance gives $C_{ij}=3G_{ij}$. Replacing the row at $i$ by the single collector term $e_i$ counts patterns with $X_i=1$. The same replacement at two sites gives the joint count. Dividing by the determinant gives marginal $G_{ii}$ and joint probability $G_{ii}G_{jj}-G_{ij}G_{ji}$. This proves the formula on the uniform table.

The ideal independent opening hands cannot already give the exact uniform report distribution. The uniform marginal at each marked exit is $893/1620$ in lowest terms. Every event in the ideal equally weighted opening list has probability an integer divided by $3^{38}$. This excludes the exact marginal. The separate covariance comparison above uses measured grants.

## Reproduce the records

Run `python3 -IBS reports.py` for the two tables. Run `python3 -IB acquire.py` with NumPy and a C compiler to regenerate the bytes. Cold starts use the ordinary ordered engine. Each continuation uses the engine’s independent legal queue. On every 256th seed, starting at index zero, the acquisition also gives the extra unit at opening and reverses service traversal. It checks all issue counts against the original release plus continuation and reads every last issue from its journal. Granting one unit to a cleared bank leaves only one moving unit until collection.

The archive begins with 38 triples of one-byte payees, with 40 for the common collector. Each 96-byte row stores the first cold doors, last cold doors, cold response counts, last walk doors and walk response counts. Each door list is a little-endian eight-byte integer with register zero the least significant ternary digit. Counts are six by six bytes, buyer first. No observer reports from the collector enter the test.

The independent reader checks all cold settlements from their opening and last reports. For each worker the two door readings determine the remainder after complete turns. Subtract these partial issues from the excess budget and add them at their recipients. Solving with $G$ gives positive integer complete turns. This balanced proposal is the legal count. A first excess issue would lack funding, and after clearance any nonempty unpaid suffix would force a cycle among its last doors. The reader also checks every rooted pattern and every single-unit walk.

The counts are an experimentally discriminating premise for the work calculation. Their identification as proper time, physical area or an acceleration remains open.
