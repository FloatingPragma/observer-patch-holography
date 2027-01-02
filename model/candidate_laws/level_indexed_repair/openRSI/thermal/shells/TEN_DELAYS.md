# One more unit at 10 permits six constant delays

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** On the [simultaneous purchases](extra_ten.py), observers 19 and 40 can keep **all their signed entries, carried marks and even assigned dates** while a change at 23 takes the least sum of three delay widths from $3\tau$ to zero. Here $\tau>0$ is a lower bound on the gaps between receipts at 23. The dates are a feasibility certificate. The [native books](extra_ten.json.gz) give no elapsed times.

One more clock comparison can still exclude six constant delays in the changed trial. **For all six to be constant, the longest receipt gap at 23 must be at least $3/2$ times the shortest under ordinary priority and at least twice the shortest under reversed priority.** Both factors are sharp. [Two intervals at 40](#two-intervals-at-40-test-six-constant-delays) test a further prediction. The first gap at 40 must exceed the fourth by exactly the interval from receipt 3 to receipt 4 at 23. The proof gives the exact cost in delay variation for tighter clocks.

## What changes at 23

Use command one at first clearance, thresholds 113 and 118, zero route and shift. Give 21 and 38 equal grants $N=40,60,80,\ldots$ together. Compare the original purchase with the same purchase plus one unit at 10 in that same admission. Hold receipt priority fixed for the comparison. Run to clearance.

Start counts at the purchase cut. Write $u_i$ for **receipt** $i$ at $u$. A posting counts either an issue or a receipt. Match issues to receipts in order on each directed link across the eight books. Use the [fresh advances](TRIADS.md#which-events-are-compared) for observers 19, 23 and 40. Write $u_i\to v_j$ if receipt $j$ first raises the greatest $u$ receipt in the past of $v$ to exactly $i$. For the ordered pair $u,v$ use delays $d_{u,v}=t_v(j)-t_u(i)$ on those advances, including all handling. Let $W_{u,v}$ be the range, maximum minus minimum. Use strictly increasing local dates obeying every matched payment, with fixed affine translations to one clock's units. The three widths used in [the release test](TWO_FALLS.md) sum to

```math
 S=W_{19,40}+W_{19,23}+W_{23,40}.
```

For each tuple $(i,k,m,j)$ below the books give all three advances $19_i\to40_j$, $19_i\to23_k$, $23_m\to40_j$.

| Purchase | First comparison | Second comparison | Is posting 12 at 23 a receipt? |
|---|---|---|---|
| Original | $(2,10,10,4)$ | $(5,17,20,7)$ | No |
| Extra unit | $(2,8,10,4)$ | $(5,17,19,7)$ | Yes |

Both priorities give this table. The direct delay minus the other two equals $t_{23}(m)-t_{23}(k)$. Its change between comparisons has magnitude at most $S$. In the original the first difference vanishes and the second covers at least $3\tau$. With the extra unit each span covers two gaps. They can now be equal, as the following assignments show. The sign of one posting at 23 distinguishes the two purchases even if the priority is unknown.

## One assignment with the same dates at both ends

Take $\tau=1$ and multiply all dates by $\tau$ for any other floor. Use the first seven dates $0,3,5,6,7,8,9$ at 23 in both purchases. By receipt seven, 23 knows the sign of posting 12. From receipt eight onwards choose its row using that sign. At the endpoints use the same rows from the first receipt. Repeat each displayed row, adding 26 per repetition. Both priorities use the same dates.

| Observer | First dates of the repeating part |
|---|---|
| 19 | 4, 10, 15, 16, 23, 26 |
| 40 | 2, 8, 11, 15, 20, 25 |
| 23 original | 10, 11, 12, 16, 18, 19, 20, 21, 22, 24, 25, 26, 27, 29, 31, 32, 33, 34 |
| 23 with extra unit | 11, 12, 13, 16, 17, 18, 21, 22, 23, 24, 25, 26, 29, 31, 32, 33, 34, 35 |

The [integer replay](ten_delays.py) gives these sets of total delays over **all** fresh advances through clearance.

| Purchase | $19\to23$ | $19\to40$ | $23\to19$ | $23\to40$ | $40\to19$ | $40\to23$ ordinary / reversed |
|---|---|---|---|---|---|---|
| Original | 1, 2 | 5 | 5 | 1, 2, 3 | 8 | 3 / 1 |
| Extra unit | 1 | 5 | 5 | 2 | 8 | 3 / 1 |

All comparable dated receipts are in strict order. Indeed any earlier receipt from another book in the past is dominated by the latest one, which made a fresh advance here or earlier. All dates are integers, so comparable receipts differ by at least one. To include issues at the three observers, date consecutive issues a quarter unit apart starting a quarter after the preceding receipt. Each starts with no surplus and gets no direct grant. An intake has at most three receipts, one per neighbour at most, and the next paying visit clears it. Thus at most three issues occur before the next receipt. A comparison leaving an issue and reaching another book first passes through a receipt. The small additions preserve strict order. The remaining five books can be inserted in topological order between assigned dates. This gives identical dates even for the **issues** at 19 and 40 across the two purchases.

## If 23 can bound its clock variation

Consider only the purchase with the extra unit. In addition to the floor $\tau$, suppose every consecutive receipt gap at 23 is at most $U\ge\tau$. Let $L$ be the sum of **all six** widths and write $[x]_+=\max(0,x)$. Then

```math
 \min L =
 \begin{cases}
 [3\tau-2U]_+ + [5\tau-4U]_+ & \text{ordinary},\\[2pt]
 {[2\tau-U]_+} & \text{reversed}.
 \end{cases}
```

**Ordinary.** Two round trips through 40 are $23_1\to40_1\to23_3$ and $23_{10}\to40_4\to23_{13}$. The first lasts at most $2U$, the second at least $3\tau$. This forces the first term on $W_{23,40}+W_{40,23}$. Two other round trips are $23_3\to19_2\to23_8$ and $23_{13}\to19_5\to23_{17}$. These cover five and four gaps. This forces the second term on the disjoint sum $W_{23,19}+W_{19,23}$.

**Reversed.** Compare $40_1\to19_2$ with $40_1\to23_2$ and $23_3\to19_2$. Repeat for $40_4\to19_5$, $40_4\to23_{11}$ and $23_{13}\to19_5$. Direct minus the other two gives one gap in the first comparison and two in the second. This forces the displayed term on $W_{40,19}+W_{40,23}+W_{23,19}$.

**Attainment.** Set $\tau=4$. In each row of the replay use periodic lists of dates starting at the first receipt, with six entries at 19 and 40 and eighteen at 23. The table names the exact lists in [ten_delays.py](ten_delays.py).

| Priority | $U$ | List | Duration per repetition | Only nonzero widths |
|---|---:|---|---:|---|
| Ordinary | 4 | UNIFORM | 72 | $W_{23,19}=4$, $W_{40,23}=4$ |
| Ordinary | 5 | FIVE | 80 | $W_{23,40}=2$ |
| Ordinary | 6 | SIX | 80 | None |
| Reversed | 4 | UNIFORM | 72 | $W_{23,19}=4$ |
| Reversed | 8 | EIGHT | 80 | None |

Take convex combinations of corresponding dates between neighbouring rows of the same priority. Order remains strict, the upper gap bound interpolates, and each width is a maximum of linear differences, hence convex. The lower bound is linear on each such segment, proving equality throughout. Use the final row of each priority for larger ceilings and rescale for other floors. In particular $S=0$ is possible even for a uniform clock at 23. That clock excludes six constants through the **other** directions.

## Two intervals at 40 test six constant delays

Keep the extra unit at 10. Write $B_j=t_{40}(j)$ and $C_s=t_{23}(s)$ for **receipt dates**. These delays start at the receipt whose news travels. A delay measured from [completion of a payout](RELAY_MARK.md) answers another question.

At 40 compare only the first and fourth gaps. At 23 compare one local interval. Set

```math
 G=(B_2-B_1)-(B_5-B_4),\qquad H=C_4-C_3\ge\tau.
```

**If all six delays are constant, $G=H$.** Thus 40 must read a longer first gap than fourth gap by exactly one measured interval at 23. A stationary translation of units is required. At 40 both pairs have unchanged marks within the gap. Every [fixed price per receipt and per advance](RETURN_PRICES.md) gives $G=0$, raw or clipped, irrespective of the prices. This excludes the six constants jointly with any such clock on X. It also excludes them with a uniform receipt clock at 40.

Here are the fresh advances used on **both priorities**. Read each column vertically as a separate link.

| $23\to40$ | $23\to19$ | $40\to19$ | $19\to40$ |
|---|---|---|---|
| $4\to2$ | $3\to2$ | $1\to2$ | $2\to4$ |
| $13\to5$ | $13\to5$ | $4\to5$ | $5\to7$ |

Within each row subtract the second delay from the sum of the first and third. The results are $B_2-B_1-H$ and $B_5-B_4$. Thus

```math
 |G-H|\le W_{23,40}+W_{23,19}+W_{40,19}.
```

On ordinary priority $40_1\to23_3$ and $40_4\to23_{13}$ are fresh. Adding these to the first column gives the same two values. Hence $|G-H|\le W_{23,40}+W_{40,23}$ there.

**A second check on both priorities.** Sum the second and fourth columns, then subtract the first. The results are $B_4-B_2+H$ and $B_7-B_5$. Thus

```math
 |(B_7-B_5)-(B_4-B_2)-H|
 \le W_{23,19}+W_{19,40}+W_{23,40}.
```

At equal intervals of 40 each test costs at least $\tau$ in the indicated widths. They overlap and cannot be added.

### Sharp cost with both clocks constrained

Keep $\tau\le C_{s+1}-C_s\le U$ and require $G\le V$ for some $V\ge0$. The least sum $L$ of all six widths is

```math
 \min L=\begin{cases}
 \max(0,\tau-V,3\tau-2U)+[5\tau-4U]_+ &\text{ordinary},\\[2pt]
 \max(0,\tau-V,2\tau-U)&\text{reversed}.
 \end{cases}
```

This minimum is **unchanged** if the restriction on $G$ is strengthened to a bound $V$ on the longest minus shortest consecutive gap anywhere at 40. In particular, for equal intervals at 40 it is $\tau+[5\tau-4U]_+$ on ordinary priority and $\tau$ on reversed priority. For the lower bounds use $H\ge\tau$ above. On ordinary priority the two widths bounding $|G-H|$ are exactly the first pair in the previous round-trip argument, disjoint from its second pair.

**Attainment.** Normalize to $\tau=1$. The [exact lists](ten_delays.py) give the following points. In each case the full spread at 40 equals $G$.

| Priority | List | Upper gap at 23 | Spread at 40 | Sum of widths |
|---|---|---:|---:|---:|
| Ordinary | UNIFORM | 1 | 0 | 2 |
| Ordinary | EVEN | $5/4$ | 0 | 1 |
| Ordinary | HALF | $5/4$ | $1/2$ | $1/2$ |
| Ordinary | SIX | $3/2$ | 1 | 0 |
| Reversed | UNIFORM | 1 | 0 | 1 |
| Reversed | EIGHT | 2 | 1 | 0 |

In the original units of FIVE, HALF replaces the dates at 40 by $(1,15,27,41,53,67)$. EVEN instead uses $1+40k/3$ for $k=0,\ldots,5$. Both retain the dates of 19 and 23. The reader scales EVEN by three to check integers throughout. Only $W_{23,40}$ is nonzero in either new assignment.

Take convex combinations of corresponding dates **after** normalizing each list. Let $u=U-1$ in these units. On ordinary priority put $s=\min(1,V,2u)$.

* For $u\le1/4$ use weights $1-4u,4u-2s,2s$ on UNIFORM, EVEN and HALF.
* For $u>1/4$ and $s\le1/2$ use weights $1-2s,2s$ on EVEN and HALF.
* For $s>1/2$ use weights $2-2s,2s-1$ on HALF and SIX.

On reversed priority use weight $\min(1,V,u)$ on EIGHT and the rest on UNIFORM. The combinations preserve strict order and meet both gap bounds. By convexity of every width the totals are at most the displayed lower bounds, proving equality. Rescale all dates for other floors.

## Why every larger purchase follows

Run `python3 -IBS ten_delays.py` here. For both priorities and both preparations it compares every signed book and both raw carried mark streams with the 20 [native trials](extra_ten.json.gz) at 40 through 120 in steps of 20. The replay adds the extra unit to 10's available balance before resuming the [payment rule](warning.py). The [mark reconstruction](triads.py) checks the two endpoint series against the matched payments.

For each preparation compare $N=40$ after 39 half-services and $N=60$ after 65. The donors pay in full through these cuts. The balances, next doors and next side agree. All payments have arrived. At every worker both carried marks rise by six. The latest known indices for 19, 23 and 40 increase by 6, 18 and 6, respectively. All are positive at the first cut and every retained index for 23 is already at least eight. Thus all retained dates move by one common period in each assignment. The same is true for every later index.

Raising both purchases by the same amount changes only the unspent donor balances through those cuts. Hence the remaining service at $N+20$ after 65 repeats that at $N$ after 39. Maxima and increments commute with the index shifts, so every later fresh advance has unchanged delay, including those using a receipt from before the cut. The prefix through 65 is covered by the 60-unit check. Both endpoints have 18 postings at the earlier cut and 30 at the later one in both preparations, so equality of their entries and marks through clearance also propagates. Iteration proves the result for the integer rule, subject to storage limits for direct trials.

The assignments give compatible times on the stated records. Measuring or deriving which gaps the observers actually use remains open. To test the six constants with the extra unit, time gaps 1 and 4 at 40 and compare their difference with gap 3 at 23. Equality is necessary. With measured errors propagate uncertainty in the unit conversion and all three readings through the width bounds. A bound inferred from only the two endpoint books cannot substitute for the third observer's record in the release test.
