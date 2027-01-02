# How much earlier exposure can the clocks allow?

**2a and 2b · OW-26 and OW-27 calibration · Bounded Level 202, opening 1486.** On 496 settings three short chains of receipts give a range test on a single preparation. At 19 measure a regular period P per **receipt**, and measure the initial separation L from supported 21 by early radar with known turnaround. Suppose 21 also has regular receipts, with unknown period and origin. In a flat comparison with the two laboratories at rest the records require
$$
 L/P\le 1/6.
$$
A larger measured ratio would require a change **by the early comparison itself** in the proposed plane. No exposure that begins later can supply it. If in addition 8 is free and the plane was flat until the central receipt of that comparison, the allowance is small for any initial velocity. For example, $L/P=167/1000$ fails on every one of the 496 settings under the positive source hypotheses below.

**Status.** The archives establish the receipt order. They contain neither this independent radar distance nor the proper periods, free-motion check and exposure measurement. A failure would challenge the joint assumptions. A variable clock, a moving laboratory or a different reconstruction can change the test. Keep the [clock based on issues in triples](DEADLINES.md) separate.

## Three transfers through 8

Follow [the signed receipts](../../../experiments/tidal_shape/registration/sky/RECEIPTS.md) on the four panels. Match each issue to its registration by directed occurrence. Start each leg at the payer’s preceding receipt, allowing arbitrary handling time. At 8 require that the incoming payment is registered before the outgoing issue. The sender of the first leg need never read a time at 8.

| From | To |
|---|---|
| 21 at $m-2$ | 19 at $k-1$ |
| 19 at $k$ | 21 at $m$ |
| 21 at $m+1$ | 19 at $k+1$ |

The [replay](corridor.py) takes the latest preceding origin available through 8 for each arrival at 21, and the earliest registration at 19 available through 8 for each issue from 21. It selects the first matching pair $(k,m)$ in increasing order. This rule leaves 496 other preparations unclassified.

| Panel | Selected $(k,m)$ | Settings per pair | Last receipt N at 19 |
|---|---|---:|---:|
| Three probes | (22,34), (36,55) | 96 | 102 |
| Three clocks | (26,40), (40,61) | 16 | 102 |
| Uneven | (28,43), (44,67) | 64 | 102 |
| Two readings | (22,34), (30,46), (42,64), (56,85) | 36 | 101 |

In the first 96 with $(22,34)$ the intermediate receipt numbers at 8 are 64, 66 and 68. Two additional chains run from 19 at 100 through 297 to 21 at 151, and from 21 at 152 through 299 to 19 at 101. These give the [longer period bounds](../../../experiments/tidal_shape/registration/sky/RECEIPTS.md#which-entries-force-the-bounds). The early test uses just three chains.

**Changed grant control.** Apply the same selection to the [twelve grant-date records](../../../experiments/tidal_shape/registration/sky/RECEIPTS.md#changing-one-grant) separately. The six ordinary-priority settings retain the same pair, (22,34) or (36,55) according to shift. Neither the advanced nor the delayed request changes it. The six reversed-priority settings still have no selected pair. Thus a changed history at 8 need not change this range test. The twelve settings include controls and are excluded from the 992 count.

## Eliminate the other clock

Use the [plane](RADAR.md#why-a-finite-echo-carries-the-past-pulse) with signal speed one and $F>0$. Support 19 and 21 at fixed spatial coordinates separated by early length L with signed longitudinal component z from 19 to 21. On 19’s proper clock put $t_i=iP$ at receipt i. Define $U(t)$ as its u coordinate, so $U'=F(U)$. The same integral $dt=du/F$ on 21 differs only by an origin. This common phase coordinate is available **under this hypothesis**. Neither laboratory reads a global clock.

The conformal light cones require an increase in u of at least $L-z$ for a forward path and $L+z$ for a reverse path. These constraints apply to every causal relay through 8 without a path shortcut. Define
$$
 A=U^{-1}(U(t_k)+L-z)-t_k,\qquad
 B_\pm=t_{k\pm1}-U^{-1}(U(t_{k\pm1})-L-z).
$$
Require these phases to be covered by the reconstruction. Let Q be the positive period of 21 and x its phase date at receipt m. The three necessary endpoint inequalities are
$$
 x-2Q\le t_{k-1}-B_-,\qquad x\ge t_k+A,\qquad
 x+Q\le t_{k+1}-B_+ .
$$
Consequently $(P+A+B_-)/2\le Q\le P-A-B_+$, or exactly
$$
 \boxed{3A+B_-+2B_+\le P.}
$$
Conversely any Q in that interval and $x=t_k+A$ satisfy the three endpoint inequalities. This is sufficiency for these inequalities alone. Realizing the relay, the other entries and the proper clocks requires further checks.

**Independent control.** A flat comparison has $A=L-z$ and $B_\pm=L+z$. The signed offset cancels. At $L=P/6$ the only period is $Q=2P/3$. With a transverse pair and 8 halfway between, direct light and immediate forwarding attain the three equalities. At smaller separation there is room for waits. No other book entries are assumed in this control.

## If neither observer has a regular receipt clock

**The three chains need just one ratio from 21.** Keep the supported plane and the same matched events. Require local elapsed proper intervals in stable units. Allow every interval to differ. At 19 let $a=t_k-t_{k-1}$ and $b=t_{k+1}-t_k$ be positive. Here b denotes an interval. At 21 form
$$
 \rho=\frac{s_m-s_{m-2}}{s_{m+1}-s_m}>0.
$$
No conversion of 21’s unit is needed. Let w be its unknown last interval expressed in 19’s units. The same elimination gives
$$
 (a+A+B_-)/\rho\le w\le b-A-B_+ .
$$
This interval contains a positive w exactly when
$$
 (1+\rho)A+B_-+\rho B_+\le\rho b-a .
$$
For sufficiency on the three projected paths take $x=t_k+A$ again. With $F_*$ an upper bound through $t_{k+1}$, this requires
$$
 \boxed{\frac{2L}{F_*}\ \le\ \frac{\rho b-a}{1+\rho}.}
$$
A nonpositive right side rules out any positive separation. On a flat blank the inequality is exact for these paths. If the unit conversion is measured independently, test the measured w as well. Regular receipts are the special case $\rho=2,\ a=b=P$.

**A change small enough to matter.** Set $a=b=P$, $L=167P/1000$ and $F=1$. The exact threshold is $\rho=667/333$. Take $w=333P/500$ and each preceding gap at 21 equal to $667P/1000$. With a transverse pair, 8 at the midpoint and no delay the three comparisons hold with equality. These gaps lie within a fraction $1/1333$ of a common period $1333P/2000$. Smaller relative deviations at 21 cannot reach the threshold, because gaps within $\epsilon$ of a common period in relative terms obey $\rho\le 2(1+\epsilon)/(1-\epsilon)$. This example tests the three paths only. The other entries can impose further restrictions.

**A check with measurement errors.** At 19 an early radar duration R and a bound D on the total extra delay in its units give $2L\ge R-D$ in the early laboratory. For positive intervals the right side of the boxed test increases with $\rho,b$ and decreases with a. Thus use the smallest R and a, the largest D, $\rho,b$ and an independent upper limit on $F_*$. Violation even at those endpoints excludes the comparison. If the intervals overlap, retain the compatible accounts. The marked payments by themselves give none of these uncertainty bounds.

## A lower bound from the early receipts

Write $q(t)=\log F(U(t))$. For nondecreasing F all three costs end by $t_{k+1}$ in a feasible comparison. They are at least the required changes in u divided by $F(U(t_{k+1}))$. Thus
$$
 q(t_{k+1})\ \ge\ \log(6L/P).
$$
In this metric $q'=F'$ and $q''=FF''=G_{19}/2$ for [the supported Einstein contraction](RADAR.md#the-independent-source-prediction). If the profile was flat with $F=1$ through $t_k$, the weighted exposure required **within one receipt interval** is
$$
 E=\frac12\int_{t_k}^{t_{k+1}}(t_{k+1}-t)G_{19}(t)\,dt=q(t_{k+1}).
$$
Under an independently established balance $|G_{19}-\kappa T_{19}|\le\delta$, replace G by the calibrated excess stress times the same coupling and widen the exposure interval by half the integral of the same weight times $\delta$, plus quadrature errors. For constant $\delta$ the balance allowance is $\delta P^2/4$. An unmeasured pulse between samples needs an independent bound. Without initial flatness keep the earlier value and slope in $q(t_{k+1})=q(t_k)+Pq'(t_k)+E$.

## An upper bound if 8 is free

Now require 8 to fall freely from early rest throughout, with no kicks. Assume the same plane covers the paths, $F=1$ through $t_k$ and $G_{19}\ge0$ through $t_N$. Thus $F\ge1$ and q is nondecreasing and convex. There is **no** assumed end to the pulse.

On these same settings two additional chains go from 19 to 8 and back between receipts 1 and 2 and between receipts $N-1$ and N. They use the first outgoing payment after the earlier receipt and the issue at 8 registered at the later receipt. The [two-deadline argument](DEADLINES.md#a-comparison-on-one-clock) applies to the actual bounding receipt events. In detail, $v_8(u)=C+J(u)$ with $J'=F^{-2}$. Taking 19 at longitudinal position zero, the two chains give $v_8(U(t_1))\le U(t_2)$ and $v_8(U(t_N))\ge U(t_{N-1})$. Subtract to eliminate C. Then
$$
 \int_{t_2}^{t_{N-1}}(F-F^{-1})\,dt
 \le\int_{t_1}^{t_2}F^{-1}\,dt+\int_{t_{N-1}}^{t_N}F^{-1}\,dt\le2P.
$$
Put $H=N-1-k$. From $t_{k+1}$ onward convexity gives $q(t)\ge E(t-t_k)/P$. Integrate $F-F^{-1}=2\sinh q\ge2q$ on that interval through $t_{N-1}$. Combining the two tests gives
$$
 \boxed{\max(0,\log(6L/P))\le E\le 2/(H^2-1).}
$$
The upper bounds range from $1/3120$ to $2/1935$. Even using the weakest bound and $e^x\le1/(1-x)$ gives $L/P<167/1000$. For uncertain calibration compare the full feasible intervals. A disjoint source measurement or a range outside this band excludes the joint reconstruction. Passing the inequalities does not establish the remaining clock, geometry or source premises.

With **unequal** durations let $S=t_{N-1}-t_k>b$, $J=(t_2-t_1)+(t_N-t_{N-1})$. Keep the same flat start and positive contraction assumptions. Convexity gives $q(t)\ge E(t-t_k)/b$ after $t_{k+1}$, so the integral is at least $E(S^2-b^2)/b$ and at most J. For $\rho b>a$ the combined check becomes
$$
 \boxed{\max\!\left(0,\log\frac{2L(1+\rho)}{\rho b-a}\right)
 \le E\le \frac{bJ}{S^2-b^2}.}
$$
Use the measured $t_k,t_{k+1}$ in the source integral, with balance allowance $\delta b^2/4$ for constant error. Every duration in this formula belongs to 19. The sole input from 21 is its local ratio. These inequalities allow one to reject a proposed physical calibration without asserting a universal rate per repair.

## Does the speed at release matter?

**The exclusion of $L/P\ge167/1000$ holds for every initial velocity of a freely moving 8 on all 496 settings.** Keep the regular receipt clocks at 19 and 21 for this numerical test, the flat start through $t_k$ and $G_{19}\ge0$ through $t_N$. Use the same geodesic of 8 with no kick. There is no required period at 8. The stronger bound on E above used early rest.

The Gravity team’s observation is that one can choose a null coordinate aligned with the motion to eliminate the unknown transverse speed. Take 19 at the spatial origin. Write $\boldsymbol x$ for the two transverse coordinates, $\boldsymbol p=d\boldsymbol x/du$ along 8 and $K=F^{-2}du/d\tau_8>0$. Both $\boldsymbol p$ and K are constant by the transverse and v translation symmetries. Timelike normalization gives $dv/du=|\boldsymbol p|^2+K^{-2}F^{-2}$. Put
$$
 W=\frac{v-2\boldsymbol p\cdot\boldsymbol x+|\boldsymbol p|^2u}{1+|\boldsymbol p|^2}.
$$
This is nondecreasing on future causal paths. For $du>0$ the numerator increases by at least $|d\boldsymbol x-\boldsymbol p\,du|^2/du$, and for $du=0$ only v can increase. At 19, $W=u$. At 8, $W=C+\lambda J(u)$ for some $\lambda>0$, with $J'=F^{-2}$ as above. The coordinate is used in the proof only. No observer needs to know $\boldsymbol p$.

Write $U_i=U(t_i)$ and $V_i=J(U_i)$. Then $dV/dt=1/F$. A return through 8 from receipt i to receipt $i+1$ bounds both u and W at 8 between $U_i$ and $U_{i+1}$. Hence
$$
 U_i-\lambda V_{i+1}\le C\le U_{i+1}-\lambda V_i .
$$
The reader checks such returns at $i=1,k-1,k+1,N-1$. Eliminate C on the early pair and on the late pair. The same $\lambda$ must satisfy
$$
 \frac{U_{N-1}-U_{k+2}}{V_N-V_{k+1}}
 \le\lambda\le
 \frac{U_k-U_1}{V_{k-1}-V_2}
 =\frac{t_k-t_1}{t_{k-1}-t_2}.
$$
Only the last equality uses the flat start. This is a necessary test even with unequal gaps.

For the regular numerical comparison let $r=501/500$. The range test gives $E\ge\log r$. Convexity from $t_k$ onward gives $F(U(t_{k+1}+sP))\ge r^{1+s}$ for $s\ge0$ within the comparison. Integrate over $1\le s\le H-1$ for the numerator and $0\le s\le H$ for the denominator. We need
$$
 r^2\frac{r^{H-1}-r}{1-r^{-H}}\le\lambda\le\frac{k-1}{k-3}.
$$
For every listed $(k,N)$ the lower bound exceeds the upper by more than $1/125$, checked with rational arithmetic. For instance $(56,101)$ requires at least 1.0464 and at most 1.0378, rounded outward. No choice of velocity, launch direction or clock at 8 can reconcile the four returns under these hypotheses. An irregular clock at 19 or 21 changes the test. A force on 8 can also invalidate the constant $\lambda$ comparison.

Run **python3 -IBS corridor.py** to check the causal chains and the rational bounds. The example ratio is a proposed discriminating measurement. In particular a mark at 19 later in the history cannot on its own date an earlier physical exposure.
