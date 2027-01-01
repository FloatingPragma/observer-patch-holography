# Which part of a delay has to be in flight?

**2b · Bounded Level 202, q97, seed 1477.** Give 131 and 170 regular pulses on the [same 2,664 releases](README.md) after 18's receipt 57. Even with all handling times free, two flights from 170 to 131 on **one purchase** must differ by more than **2/7 of a period at 170**. This limit is sharp. Two purchases also reverse the causal order of a specified pair of pulses. The same two lists of pulse dates with the same relative origin cannot transfer, even if those lists are irregular.

[Replay](flight.py) · [Earlier clock test](../../../../radar/README.md) · [Six and seven extra buyers](../../relay/PULSES.md) · [Intake closes including handling](README.md)

A [separate test on 64 settings](PRICE.md) allows the pulse dates to depend on four more readers.

## What one extra buyer changes

Compare B/27-44-71 with B/0-27-44-71. Here B before a slash names the preparation. The signed local word lists each issue or receipt with the peer's name. At 131 all 104 entries agree. Its 12th and 13th receipts from 170, called $A_{12},A_{13}$, are at lifetime credits 67 and 70 in both cases.

At 170 write $S_i$ for the actual issue to 131 matched to $A_i$, and $B_j$ for the $j$th receipt from 135. Pulses $B_{15},B_{16}$ are at lifetime credits 53 and 56. The two 88-entry words differ only at two adjacent swaps, positions 72–73 and 78–79.

| Extra buyers | Order at 170 | Interval between issues compared with the pulse interval |
|---|---|---|
| 27, 44, 71 | $B_{15},S_{12},S_{13},B_{16}$ | shorter |
| add 0 | $S_{12},B_{15},B_{16},S_{13}$ | longer |

This reversal needs only the measured orders. It can be checked by comparing the two signed words with 170. Equality of 131's word says nothing about extra reports received in another registration. An elapsed time obtained by adding fixed positive costs for each type of entry would give different B intervals, since the first contains two additional issues to 131. If instead the two pulse intervals transfer in a common ratio $p$, in units of each B interval the flight difference $F_{13}-F_{12}$ goes from above $p-1$ to below $p-1$. Here $F_i=A_i-S_i$ in comparable units. No guess for the duration of intake or of a service is needed.

## A joint limit on flights and clock offsets

Use the three moved openings and the [signed purchase selection](../../relay/trials.py). The following tests give identical limits on the 2,664 purchases alone and after including the 321 reversed-priority controls and 48 [longer purchases](../../relay/challenge.py). Each purchase must respect the local orders and every matched issue before its receipt. The hypothesis under test assigns dates in units of one B period,

$$
 B_j=j-1,\qquad A_i=\alpha+(i-1)p .
$$

Only $p$ must transfer. The origin difference $\alpha=A_1-B_1$ may vary. Impose three upper bounds, all in B units.

* $W$ bounds the range of $\alpha$ across purchases.
* $D$ bounds the largest minus the smallest flight from 170 to 131 **within each purchase**.
* $M$ bounds every individual flight from 170 to 131.

Other contacts are constrained by order only. A bound of no interest can be dropped. Put $H(p)=\max(2p-2,8p-9)$. Strict dates exist **if and only if**

$$
\begin{gathered}
 8/7<p<6/5,\qquad W>\max(0,7-6p),\\
 D>H(p),\qquad M>H(p),\qquad M+W>3p-3 .
\end{gathered}
$$

The same test works if $M$ bounds only the range of all the flights pooled across purchases. For instance at $p=7/6$ the within-purchase limit is $1/3$. A pooled range near $1/3$ needs an offset variation near $1/6$ or more. An arbitrarily small positive offset variation permits a pooled range just above $1/2$.

### Two purchases force the entire region

A/14-29-31-50 and A/14-31-46-50-71 give **all** the necessary bounds. Even the first alone forces the period interval and both flight differences. This makes the $2/7$ exclusion independent of rate transfer to other purchases.

* On A/14-29-31-50, $A_5\prec B_7$ and $B_{15}\prec A_{12}$ force $7p>8$. On A/14-29-31-50, $B_2\prec A_1$ and $A_{11}\prec B_{14}$ force $10p<12$.
* On A/14-31-46-50-71, $B_{14}\prec S_{11}\prec A_{11}$. On A/14-29-31-50 both $A_{11}\prec B_{14}$ and $A_5\prec B_7$. The first purchase has $\alpha>13-10p$, the second $\alpha<\min(13-10p,6-4p)$. The opposite orders of $A_{11},B_{14}$ alone rule out transferring both pulse lists with a common relative origin.
* On A/14-29-31-50, $B_8\prec S_6$, $B_{15}\prec S_{12}$ and $S_{14}\prec B_{17}$. Consequently $F_{14}-F_{12}>2p-2$ and $F_{14}-F_6>8p-9$. These prove the within-purchase and pooled tests.
* Compare A/14-29-31-50 with A/14-31-46-50-71. Since $S_{14}<16$ on the former and $S_{11}>13$ on the latter, subtracting gives $F_{14}-F'_{11}>3p-3-W$. Every flight is positive.

### Why these comparisons suffice

The [integer replay](flight.py) retains three chains of events, the A and B pulses and the issues S. At every signed entry it propagates the latest event on each chain in its causal past. A receipt takes the maximum of its local and incoming triples. Comparing against these latest predecessors checks the entire transitive order since each chain is increasing. Every strict dating of these chains extends to the other entries by inserting them in predecessor order in the gaps. For tied dates use weak order. The [insertion argument](README.md#how-to-check-the-dates) requires only finiteness.

First fix just the pulses. Each comparison $B_j\prec A_i$ gives a lower bound $j-1-(i-1)p$ on $\alpha$. The reverse comparisons give upper bounds of the same form. In each purchase let $l$ be the greatest lower bound and $u$ the least upper bound. The replay verifies $l\le u$ at $8/7,6/5$ and $l<u$ at $7/6$. Interpolation gives strict pulse dates throughout the open interval when offsets may be chosen separately. Insert all remaining events strictly for an auxiliary assignment at the desired $p$.

Now allow equality temporarily. These four cases suffice. Entries in each row are in units of $1/q$ of a B period.

| $q$ | $qp$ | $qW$ | $qD$ | $qM$ |
|---:|---:|---:|---:|---:|
| 7 | 8 | 1 | 2 | 2 |
| 6 | 7 | 0 | 2 | 3 |
| 6 | 7 | 1 | 2 | 2 |
| 5 | 6 | 0 | 3 | 3 |

At each vertex take $L$ to be the greatest $l$ over the menu. Choose $\alpha=\max(l,L-W)$. Let $k_i$ count B pulses before issue $S_i$ and set

$$
 m=\min_i(A_i-B_{k_i}), \qquad
 S_i=\min(A_i-m,B_{k_i+1}).
$$

Omit the second argument if the next B pulse is absent. Every $k_i$ is positive here. The replay checks all weak orders on the three chains and all three budgets at these dates.

For clarity, at fixed $p$ it suffices to take $D=H(p)$ and move $W$ from $\max(0,7-6p)$ to $3p-3-H(p)$ with $M=3p-3-W$. Higher budgets only relax the constraints. Both ends of this segment are linear in $p$ on either side of $7/6$, and coincide at $8/7$ and $6/5$. Hence the four normalized rows span all the required weak assignments by convex combination. With strict budget slack, mix in a sufficiently small positive fraction of the auxiliary strict assignment at the same $p$. All orders become strict and all budgets hold. In particular the infimum $2/7$ is approached as $p$ tends down to $8/7$.

## Replay and scope

Run `python3 -IBS flight.py` here to check the six witnesses, or add `--all` for all 3,033 books. There are 64 distinct projected orders in the full test. C/46-50 and A/0-12-27-44-46 independently verify the lower and upper period tests. The longer purchases check whether the bounds obtained from the shorter ones still suffice. Internal array indices begin at zero.

The issue and receipt positions come from the law. Regularity, rate transfer and physical duration remain hypotheses. These comparisons do not separate distance from propagation speed, identify a free probe, or measure a gravitational response. The bound for [intake closes](README.md) uses different endpoints, two directions and units of the period at 131. Subtracting the two limits cannot measure handling.
