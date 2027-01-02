# A sharp range test on all eight books

**2a and 2b · OW-27 calibration · Level-indexed repair v0.1, bounded Level 202, opening 1486.** What exposure would let 19 measure a range of 0.167 receipt periods to 21? On the ordinary priority there is a sharp answer even when **the same signed prefix at a given station must receive the same local date across preparations**. The answer also constrains [two particular payments and a bearing](PAID_PAIR.md).

Use the [496 selected settings and six separate grant controls](CORRIDOR.md#three-transfers-through-8). Fix the [supported plane](MOTION.md) and light speed one. The eight laboratories have fixed spatial positions. Take receipt period P of 19 as unit, with an independent early range $L=0.167$ to 21 and $\lambda=2L$. Assume 21 has a steady, initially unknown receipt period Q. The other six stations need no receipt rates. Allow causal delays, including a hold between first arrival and registration. Compare strictly ordered signed entries. Payments to 42 have no measured return.

Use the common phase parameter S with $dS=du/F(u)$, equal to proper time up to a constant at each supported site. Set $S=i$ at receipt i of 19. Write $t=S-k$ relative to the selected central receipt, $u=U(t)$, $U'=e^q$, $q=\log F(U)$. Assume q continuously differentiable, nondecreasing and convex, zero through $t=0$. Define $E=q(1)$. Under the [supported contraction hypothesis](MOTION.md#how-much-exposure-the-range-requires) this is the weighted integral of the contraction over one period. Inferring it from a field detector requires a [separately calibrated source and response](RADAR.md#the-independent-source-prediction).

**Result.** The possible E, allowing the shape of q and the positions to vary subject to these conditions, are exactly
$$
 E>E_*,\qquad \int_{0.667}^1 e^{E_* t}\,dt=0.334,
 \qquad 0.0035974123602<E_*<0.0035974123603.
$$
Even a single selected history needs the strict inequality. Above it a common local dating rule, a common Q and one set of distinct positions suffice for all 502 settings. The alignment of the field onset and of the origin at 21 relative to 19 is supplied for each k. The rule assigns dates to observed entries. It neither generates the payer sequence nor establishes those dates as the law's own proper times. The [flat control with prompt registration](PRIORITY.md) also treats the other priority.

## Lower bound from three paths

Let z be the signed longitudinal displacement from 19 to 21, $a=L-z$ and $b=L+z=\lambda-a$. These are the minimum forward and reverse u costs. The [three paths](CORRIDOR.md#eliminate-the-other-clock) give, in t units, for 21's receipts $m-2,m,m+1$,
$$
 Y=X-2Q\le-1-b,\qquad X\ge f_x,\qquad Z=X+Q\le1-g_x,
$$
where for any upper bound $x\ge E$,
$$
 f_x=\log(1+xa)/x,\qquad g_x=-\log(1-xb e^{-x})/x .
$$
At zero take the limits a and b. These are minimum times under the envelope $q(t)\le xt$ on $[0,1]$. Eliminate X and Q to obtain $C_x(a)=3f_x+b+2g_x\le1$. See [the unequal interval test](RATIO.md) for a version without steady periods.

For $0<x\le0.0036$ this is strictly concave in a, since
$$
 C_x''=-3x/(1+xa)^2+2x/(e^x-xb)^2<0
$$
by $e^x>1+x\lambda$. It decreases in x at each endpoint by the flight integrals. At $a=\lambda$ even $C_{0.0036}>1.00139$. At zero it reaches one exactly at the root stated above, unique by strict increase of the integral. Thus equality at the root would require $a=0$ and equality on the entire final flight interval $[0.667,1]$. Contact with the chord at any interior point forces q affine on $[0,1]$, contrary to the initial derivative zero. This proves necessity.

## One date for each local record

Fix $E>E_*$. First use $q=E\max(t,0)$ and place all stations except 19 together at 21, with $z=L$. A transfer requires nondecreasing phase, plus a u cost of $\lambda$ only for the final step into 19. We will leave positive room on **every** comparison before smoothing and separating the sites.

Set $Q=0.667+\delta$ with $\delta>0$ sufficiently small, below $10^{-5}$. Date receipt h at 21 locally by Qh. Its conversion to 19's phase convention for central index k is
$$
 B_k(h)=k+\delta+Q(h-m_k),\qquad m_k=1+3k/2 .
$$
At both anchors date successive issues just after the preceding receipt with fixed tiny positive local increments. Put issues before the first receipt near local date $-100$. The other six stations will use S itself for their local dates.

[The replay](margin.py) identifies prefixes by site and complete signed sequence through the entry, across all settings. Join successive prefixes at each of the six stations and join each internal issue to its registration by directed occurrence. Each issue from an anchor gives a lower bound at its receiver. Each registration at an anchor gives an upper bound at its sender. There are no direct transfers between anchors. This graph on **150,152** prefixes is acyclic. Propagate the latest preceding receipt i for each lower anchor and setting index k to every reachable upper receipt j with setting index r. Earlier i give weaker bounds. The check includes paths assembled across different preparations.

| Earlier → later anchor | Checked for every propagated bound with $i>0$ |
|---|---|
| Same | $j>i$ |
| 19 → 21 | $2j-3i-2\ge0$, equality requires $i\ge r$ |
| 21 → 19 | $3j-2i+1\ge0$, equality requires $k=r,\ j\ge k-1$ |

Here $22\le k,r\le56$ are even, receipt indices at 21 are below 200 and those at 19 at most 102. Before-first issues are early enough for every upper bound. For 19 to itself one period more than covers $\lambda$, as $U'\ge1$. At 21 the offsets vary by less than 0.018, less than one Q. For different anchors write
$$
 B_k(i)=2(i-1)/3+\delta+(Q-2/3)(i-m_k).
$$
The correction has magnitude below 0.07. Positive slack in the table gives at least $1/3$ before correction toward 21 and at least $2/3$ toward 19 since $3j-2(i-1)=(3j-2i+1)+1$.

On equality toward 21, $j\ge m_r$ so the correction is positive. On equality toward 19 put $h=j-k$, odd and at least $-1$. The lower phase relative to k is $\delta+Q(3h-1)/2$. For $h=-1$ the available u increment is $\lambda+\delta$ in the flat part. For $h\ge1$ the phase duration is
$$
 D(h)=1-Q-\delta-(3Q/2-1)(h-1)>0.28 .
$$
The available u increment $e^{Eh}(1-e^{-ED(h)})/E$ increases with h. Its logarithmic derivative is at least $E-(3Q/2-1)/D(h)>0$. At $h=1,\delta=0$ the increment exceeds $\lambda$ by the root test. Choose $\delta$ sufficiently small to retain this strict margin.

Thus every lower bound precedes every reachable upper bound with room for the required flight. On this finite graph choose a small common positive gap per edge and issue increment, smaller in total along any path than its slack in phase units. In topological order take the latest incoming lower bound plus the gap, with an arbitrarily early floor for unconstrained entries. The resulting dates agree on identical prefixes. Round the corner in q by raising the slope continuously from zero to a constant over $[0,\epsilon]$ and rescaling to retain $q(1)=E$. Move the six uncalibrated stations slightly apart in three dimensions, keeping 19 and 21 fixed. Continuity preserves the finite list of strict inequalities. Send directly at issue and hold until registration. This completes the construction on the stated comparisons.

Run **python3 -IBS margin.py** for the graph and the [rational bounds](ratio.py) on the exponential integrals. It also locates both pairs of transfers for [the timing and bearing test](PAID_PAIR.md). An independent clock rule, prompt detection or a required alignment across different k can further restrict the construction.
