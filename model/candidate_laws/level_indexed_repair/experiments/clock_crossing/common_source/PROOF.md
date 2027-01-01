# Which responses follow from three local experiments?

**Level-indexed repair v0.1 · Complete Level 0 · 1, 2a and 2b.** The final law remains open. See the [measurements](README.md) and the [payment rule](../../../SPEC.md). All times in this calculation are readings of specified counters. The visit indices below occur only in the proof about the law.

## What one receiver can recover

Write $L=3I-A$ with $A$ the symmetric working contact matrix. Every worker can reach a collector. The sum of squared differences across working links plus the squares at the working ends of collection links makes $L$ positive definite. Write $J=L^{-1}$. A turn means three consecutive issues from one station. Each door then gets one issue.

Consider a closed purchase with as many residents at the end as at the start and whole numbers of turns everywhere. If $d$ lists the turns and $f$ the net inputs then $Ld=f$ by counting issues and receipts. This premise is checked on the paid copies. Below we derive the corresponding calculation for a repeated block after just one opening.

Take a receiver $c$ with three distinct working neighbours $N$. With a deposit at $c$ alone the local net outflow $D$ gives the amount supplied. The receiver's turns divided by $D$ give $u=J_{cc}$. Receipts from $i$ divided by $D$ give $h_i=J_{ic}$. With a deposit at $j\in N$ alone, divide receipts from $i$ by turns at $c$. The result is $J_{ij}/h_j$ by symmetry. Assume these denominators are positive. Take two different $j$ and let $s$ be the remaining neighbour. Reciprocity leaves just one entry unknown, fixed by row $c$ of $LJ=I$,

$$
J_{ss}=3h_s-\sum_{i\in N,\ i\ne s}J_{is}.
$$

Thus the receiver can recover the four by four block even with no deposit at $s$. In the order $(3,6,12,0)$ the two calibrations give

$$
3240 J_{\rm local}=
\begin{pmatrix}
2746&1639&1639&1720\\
1639&2638&1099&1180\\
1639&1099&2638&1180\\
1720&1180&1180&2800
\end{pmatrix}.
$$

Moving a unit of funding from $c$ to $i$ changes the response by column $i$ less column $c$. The work matrix of these contrasts is $G_{ij}=J_{ij}-h_i-h_j+u$. Here its diagonal is $13/20$ and its other entries are $7/40$. Its eigenvalues are $1,19/40,19/40$. These three directions concern changes in purchases. A spatial interpretation would require an independent measurement of lengths and angles. The [tree comparison](../../../openRSI/community/loop/SPHERE.md) concerns a different statistic of the same kind of graph.

## 1 · Why the clocks repeat on a single deposit

Give each passive worker one resident. Let the supplied set $S$ lie on a single lane. First reason about a supply large enough to keep all three doors at every member of $S$ paying on every visit. We bound below the funding needed for a finite observation. Each passive worker receives at most three units between visits, so it pays every extra unit at its next visit.

Let $w$ be one on $S$, zero at collection and the average of its three neighbours at every passive worker. For the passive set $U$ write $B=L_{UU}^{-1}$, so $w_U=B A_{US}\mathbf1$. These numbers are rational. Let $P$ be the least positive integer with all $p_i=Pw_i$ integral.

Count cumulative issues $X(t)$ through $t$ visits to the supplied lane and the corresponding responses of the other lane. An initial empty visit when the supplied lane is odd has no effect. Set $X(0)=0$ and $X_s(t)=3t$ on $S$. In this calculation each contact carries a nondecreasing function of the sender's cumulative issues,

$$
F_{ij}(x)=\lfloor(x+r_{ij})/3\rfloor,\qquad r_{ij}\in\{0,1,2\}.
$$

The first door fixes the offsets. At passive stations on the supplied lane add the incoming $F$ values at $t-1$. At passive stations on the other lane add them using the results at $t$. This recurrence counts issues from the actual rule, including the one response of lag.

Put $b_i=3p_i$. Up through $P$ the source counts are bounded by $b$ and the passive counts are too, by induction using $F_{ij}(b_i)=p_i$ and harmonicity. Starting with $X(P)\le b$, monotonicity and $F_{ij}(x+b_i)=F_{ij}(x)+p_i$ give

$$
X(t+P)\le X(t)+b \quad(t\ge0).
$$

For a passive site the three rounding errors total between $-2$ and $2$. Lag omits at most one payment per contact. Thus $L_{UU}X_U(t)/3-t A_{US}\mathbf1$ lies between $-5$ and $2$ entrywise. By the minimum principle $B$ has nonnegative entries. Consequently

$$
-15 B\mathbf1\le X_U(t)-3tw_U\le 6 B\mathbf1.
$$

Sum the nonnegative integer deficits $X(t)+b-X(t+P)$ over each residue class modulo $P$. The differences telescope, so the total over all times and workers is at most $21P\mathbf1^T B\mathbf1$. Equality $X(t+P)=X(t)+b$ must therefore occur at a finite $t$. Once true it propagates one step at a time by the recurrence. The door positions then agree and the same issue and receipt slots recur, with the same priority order. Carried labels require a separate check. Any repeating regime that restores all hands and pending inputs after $q$ turns must have passive turns $qw_U$ by balance. Hence $P$ divides $q$. A single receiver can have a much shorter word.

**Finite funding.** This proof uses indefinite supply only to locate a repeat. In each measured opening the reader finds the first equality at $t_0\le 256$. Initial funding covers that calculation through $t_0+P$, even ignoring returns. From $t_0$ every period contributes $p_i$ turns at $i$ and $a_i=\sum_{j\sim i}p_j$ credits there. Count collectors as zero. Each supplied station spends $D_s=3P-a_s$ per period. Through $m$ further periods, $3(t_0+1)+m\max_s D_s$ extra units per source suffice. Indeed the net drain per completed visit including returns is nonnegative, and three units cover the next issue before its returns. The test checks this bound for $m=\lceil17257/p_3\rceil$. For the directed windows it checks even the no-return budget through $t_0+(3+\lfloor256/\min_i p_i\rfloor)P$. At most one payment per directed link arrives per visit. Thus the 257th mark lies after startup and both subsequent windows fit.

## 2a · A different source and a different clock

For any supplied subset in the measured block, $Lw$ vanishes off $S$. Write $\lambda=(Lw)_S$. Then

$$
\lambda=J_{SS}^{-1}\mathbf1,\qquad w_i=J_{iS}\lambda,\qquad D_s=P\lambda_s .
$$

This recovers local rates and consumption from the single receiver's calibration. It does not determine the denominator of the whole graph. With one supplied station, both the turns and all incoming counts in a period are proportional to its column of $J$. This justifies repeating the calibration without subsequent purchases. When only a shorter local period is read, the same ratios hold if the whole block is a repetition of it. The finite prefix test and the independent whole-period comparison check that condition here.

**The previous receipt matters.** A receiver adjacent to at least one continuously paying neighbour sees successive groups of distinct increasing priority slots, each containing a common slot. The last slot in one group is at least the first slot in the next. Hence a new group starts exactly at a nonincrease. For consecutive received slots $a,b$ use the positive increment

$$
1+((b-a-1)\bmod 3).
$$

The sum telescopes to three times the number of group boundaries plus the change in slot. It gives exactly three units between consecutive receipts from any continuously paying neighbour. The receiver can use this rule without being told which neighbour qualifies. The phase spacing inside a group is conventional. Other strictly increasing choices of phase give the same whole turns. The proof does not cover a gap in supply or an unobserved group.

**Sharp price bound.** At 3 take whole periods with any nonempty subset of $(6,12,0)$ supplied. Let $r_S$ be the three incoming counts per supplied turn in that order. On these windows every outgoing door count equals a third of total receipts. Pricing each of six local operations by a fixed number therefore reduces to a linear functional on $r_S$. The price follows the contact when intake priority changes. The measured rates obey

$$
r_{\{6,12,0\}}=(1,1,1)
=\frac{1319}{2370}(r_{\{6\}}+r_{\{12\}})+\frac{119}{237}r_{\{0\}}.
$$

The weights sum to $R=638/395$. If the worst fractional error from one turn is $e$, then $R(1-e)\le1+e$, so $e\ge243/1033$. Equality holds. Multiply the three receipt prices $(42/79,42/79,218/395)$ by $1-e$ and assign zero to issues. Before that rescaling the three singles read one, the pairs read $2579/1850$ or $5276/3737$, and the triple reads $R$. This is a minimum within fixed additive prices for those totals, with no nonlinear conversion. It is not a bound for arbitrary clocks.
