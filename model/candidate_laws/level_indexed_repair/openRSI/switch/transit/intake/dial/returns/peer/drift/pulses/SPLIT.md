# A prediction 131 can make ten receipts in advance

**2a and 2b · bounded Level 202, q97, seed 1477.** On two announced purchases, the mark at 131's credit 107 is **160 or 161**. At credits 117, 121 and 124, time the two successive intervals. With mark 160 the proposed clock puts the middle event halfway. With mark 161 it puts it **past 61.9%** of the way. The mark was predicted from disclosed records and verified by direct registration. The interval fraction still needs an independent timer.

[Original purchases](FURTHER.md) · [Pulse order and rates](further.py) · [Direct registration](arrival_native.py) · [What can be read on arrival](ARRIVAL.md)

[A test with all available partners](GAINS.md) asks which interval ratios 131 can reproduce from credit gains and door counts.

## Same histories for both observers

Use opening B at 18's credit 57 with ordinary priorities. On the collar move one unit from 46 to 14 and add seven at each buyer, two at 135 and one at either 27 or 31. Announce these two options without telling the observer which was used. Let $A_i$ be 131's $i$th receipt from 170 after the cut. Let $B_j$ be 170's $j$th receipt from 135. Write $N$ for the length of 135's signed book after the cut in the causal past of a pulse.

* At 131 the first 201 signed entries agree through $A_{29}$, as do all 101 credit marks from 170. At 170 the first 174 signed entries agree through dispatch 29, as do all 87 credit marks from 131. A deterministic timer using these histories alone has to give the same answer. This includes any fixed prices for separate incoming or outgoing doors.
* Register 170 with 135 instead. Just before dispatch 28, 170 receives a payment from 215 at credit 101. It carries the first distinguishing mark of 135, **117 or 118**.
* Register 131 with 100. The first 83 marks from 100 agree. At credit 107 of 131, ten receipts before the first stop, **160 identifies 27 and 161 identifies 31**. The direct replay checks these two numbers under both service traversals, with the same signed books as in the mutual registration.

The separate registrations use matched copies. For the forecast at 131 only the registration with 100 is needed once the two alternatives and the calibration are supplied.

| Extra buyer | $N(A_{27})$ | $N(A_{28})$ | $N(A_{29})$ | First duration divided by the sum |
|---|---:|---:|---:|---|
| 27 | 188 | 194 | 200 | $1/2$ |
| 31 | 188 | 196 | 200 | $(P+8C)/(2P+12C)$ |

## A sharp bound with neither rate supplied

Test $t(A_i)=a+P(i-1)+CN(A_i)$ and $t(B_j)=Qj+CN(B_j)$ with common $a$, positive $P,Q$ and $C\ge0$. Use only the pulse orders on the [3,275 settings and 24 further purchases](FURTHER.md#further-purchases-with-two-units-at-135). The following three inequalities suffice for a lower bound.

| Purchase | Signed order | Constraint |
|---|---|---|
| B with two extra at 135 and one at 71 in this experiment | $B_{25}\prec A_{20}$, equal $N$ | $a>25Q-19P$ |
| A with six extra each and one at 71 | $A_{28}\prec B_{33}$, $N$ rises by two | $a<33Q-27P+2C$ |
| A with extra units at 27, 29, 46 and 71 | $A_{11}\prec B_{14}$, $N$ rises by two | $a<14Q-10P+2C$ |

Thus $2C>\max(8P-8Q,11Q-9P)$. The terms cross at $Q/P=17/19$. Hence **$C/P>8/19$**. The replay checks every lower and upper constraint at $(P,Q,C,a)=(19,17,8,64)$ with weak inequalities. Increasing $C$ by any $\epsilon>0$ raises every upper limit by at least $\epsilon$ without increasing any lower limit. Increasing $a$ by $\epsilon/2$ therefore makes all comparisons strict. This proves sharpness for the two pulse trains.

The difference of fractions in the table is $C/(P+6C)>8/67$. Absolute error at most $4/67$ per fraction leaves the two predictions disjoint. For the wider stops $A_{10},A_{17},A_{28}$ the prefix triples are $(74,123,194)$ at buyer 0 and $(74,123,196)$ at buyer 31. If $r$ is the second duration divided by the first, $3r_{31}-2r_0=11/7$ and $r_{31}-r_0=2C/(7P+49C)>16/525$.

## What survives a nonlinear price?

Replace $CN$ by one function $F(N)$ common to these purchases. The A setting with six extra each and one at 0 has $B_{33}\prec A_{28}$ at equal lengths 196, requiring $a>33Q-27P$. The second row above has lengths 194 and 196, forcing $F(196)>F(194)$. Thus the middle fraction on 31 still exceeds the one on 27. The first interval grows and the total stays the same. This uses one function of the **length**. Two different signed words of a given length need not receive the same price under a function of their contents.

The size of the difference is no longer bounded away from zero. From any strict linear fit add an arbitrarily large common step to $F$ at 189 and keep the increment for all larger lengths. This preserves every order because reached lengths never decrease. Both totals grow by that step and the difference of the first durations stays fixed. The half prediction and the error threshold therefore test linearity as well as the rate hypothesis.

## What changes if 135 reads the entries themselves?

[An independent comparison](../../../../radar/BALANCE.md#can-131-read-the-ratio-from-its-own-journal) gives a stronger lower bound on $F(196)-F(194)$ for length alone. Here is a control that removes even the sign by allowing the **contents** of the reached prefix. Keep $P=46$, $Q=40$, $a=129$ and a maximum price of 26. Use the same rule on every purchase.

Charge 26 per entry. If entry two is the first dispatch to 170, thereafter charge only for issues to 100 or 170, still at 26 each. Whether to switch can be read from the prefix itself. No buyer or pulse label enters this choice.

On the 3,275 and twelve concentrated settings the first dispatch is fourth. All dates stay fixed. On the twelve further settings it is second, following an issue to 100. The exact common offset interval on these twelve becomes $(128,146)$. Every pulse order still holds. On both 27 and 31 there are two charged entries in each interval, predicting half on both. The extra entries 195 and 196 are a receipt from 170 and an issue to 174. Neither earns a charge. The switch was chosen after comparison. It is a rival on the two trains, with no claim about a third clock or the continuing unit grants.

### A rival for every finite menu without a price cap

Count only 135's issues to 170 in the reached prefix. On every $A_i\prec B_j$ this count grows by at least one by [direct delivery](FURTHER.md#why-a-mark-suffices-at-170). On every $B_j\prec A_i$ it cannot decrease. Hence for **any finite menu** with positive local rates one sufficiently large offset clears all lower limits and one sufficiently large price then clears every upper limit. No buyer or special entry number is needed. This argument only dates pulses.

At $P=46,Q=40,a=129$ a price of 72 per such issue works on all 3,275 plus 24 purchases. At 71 it fails on C with ten extra each. There $A_{38}\prec B_{44}$, the count rises from 43 to 44 and the two dates would tie. Both 27 and 31 in our two-trial comparison have the relevant issues at 188, 194 and 200. Both middle prefixes include exactly 33 such issues, so the halves agree on both trials. Further finite pulse orders alone cannot exclude this family while allowing the price and offset to grow. A separately justified bound, an independent interval or the [requirement of one calibration over continuing histories](RATES.md) can change the conclusion.

## A control available on the mutual registration

Move the single extra unit to 5 or 12. At $A_{29},A_{30},A_{31}$, credits 124, 127 and 129, all 211 signed entries through the third stop still agree. At credit 126 the mark from 170 splits for the first time, **104 on 5 and 103 on 12**. The two triples of lengths are $(200,212,218)$ and $(200,206,218)$. The first fraction is above half on 5 and below half on 12 at any positive linear prices, even chosen separately. With the common lower bound on $C/P$ their difference exceeds $24/91$. A mark from the same peer now suffices.

Run `python3 -IBS further.py` and `python3 -IBS arrival_native.py`. Add `--acquire` without `-S` in the reference environment to repeat the registrations. These are tests of a calibration on a finite domain. The [continuing grant criterion](RATES.md) excludes extending any one such rate pair to all buyers indefinitely.
