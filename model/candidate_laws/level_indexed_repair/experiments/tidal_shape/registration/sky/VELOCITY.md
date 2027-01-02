# Can any launch velocity meet the return deadlines?

**2b · OW-26 and OW-27 · bounded Level 202, opening 1486.** After every receipt except the last, 19 pays 8, which registers the payment before issuing the next return. The same comparison works at 40 through 23. The [signed records](velocity.py) give 101 consecutive brackets in 704 settings and 100 in the other 288, on each link.

Suppose 19 stays supported in the [plane reconstruction](../../../../openRSI/clock/returns/RADAR.md) and 8 follows one free trajectory. Give 8 **any** initial velocity, transverse motion, separation, and causal handling and registration delays. Can 19 still predict a late return without access to 8’s clock?

Yes. For example, start 19’s own time at receipt 1. Take equal intervals P through receipt 101. Use a nonnegative pulse with the slope defined below at least $0.00115/P$ from receipt 42 onward. **Receipt 102 must come later than $101.01549P$.** A return at $101P$ would contradict this joint account. The archive gives the order. It does not give these physical durations, pulse strength or the free motion. A nearby supported relay can still meet the deadlines.

## Eliminate the velocity and distance

Write $u,v,\mathbf x$ for the two null and two transverse coordinates of the proposed account. Its line element is $F(u)^{-2}(-du\,dv+d\mathbf x^2)$ with $F>0$. Put 19 at $\mathbf x=0$, $v=u$. On 19’s proper time t write
$$
 U(t)=u,\qquad V(t)=J(U(t)),\qquad J'(u)=1/F^2,\qquad
 U'=e^q,\quad V'=e^{-q},\quad q(t)=\log F(U(t)).
$$
An additive constant of either integral is immaterial.

Translation in v and the transverse directions gives $du/d\tau_8=K F^2$ with constant $K>0$ and constant $\mathbf p=d\mathbf x/du$. The proper-time norm gives $dv/du=|\mathbf p|^2+K^{-2}/F^2$. Use a second comparison
$$
 W=\frac{v-2\mathbf p\cdot\mathbf x+|\mathbf p|^2u}{1+|\mathbf p|^2}.
$$
It never decreases on a future causal path. For $du>0$ the derivative of the numerator is at least $|d\mathbf x/du-\mathbf p|^2$ by the light cone. For $du=0$ only v can increase. At 19, $W=u$. On 8, $W=c+\rho J(u)$ with $\rho=K^{-2}/(1+|\mathbf p|^2)>0$.

Let $t_i$ be 19’s receipt $i+1$, indexed from zero. Use subscripts for values of U and V on those readings. Every visit to 8 between $t_i$ and $t_{i+1}$ must stay between the two endpoints in both u and W. Thus each observed bracket requires
$$
 \boxed{L_i=U_i-\rho V_{i+1}\le c\le U_{i+1}-\rho V_i=H_i.}
$$
One pair $(c,\rho)$ must work throughout. Conversely, for these brackets alone choose a purely longitudinal geodesic $v=c+\rho J(u)$. Each rectangle contains a point of this path since v increases continuously. The points are ordered by the disjoint u intervals. Both causal legs are possible on the axis and can include waits. Closed bounds allow coincidences. Strict slack allows interior visits. This proves sharpness for the selected chains before imposing any other observations.

## Predict a date using three brackets

For $m$ intervals numbered 0 through $m-1$, let k be a middle interval with $2\le k\le m-3$. Combine $L_0,L_{m-1}\le H_k$. The implied interval for the unknown rate is
$$
 \frac{U_{m-1}-U_{k+1}}{V_m-V_k}\le\rho\le
 \frac{U_{k+1}-U_0}{V_k-V_1}.
$$
For a proposed last date, compare those two ratios. Equivalently the last return requires
$$
 V_m\ge V_k+(U_{m-1}-U_{k+1})\frac{V_k-V_1}{U_{k+1}-U_0}.
$$
This test allows unequal periods. Propagate the uncertainties in 19’s intervals and use the whole allowed source range before excluding a return.

**A lower bound on the slope suffices.** The ratio of the left rate bound to the right one cannot decrease when a nondecreasing function is added to q. Both factors compare a later and earlier interval, once for $e^q$ and once in reverse for $e^{-q}$. A constant shift cancels. Hence if $q'\ge0$ before receipt K and $q'\ge b>0$ afterwards, the easiest profile to satisfy is $q=b(t-t_{K-1})_+$. No shape or onset of the actual pulse has to be chosen. The same argument allows arbitrary time-dependent lower bounds on $q'$.

**Where b would come from.** In this plane $q'=F'$ and $q''=G_{19}/2$ for the supported Einstein contraction. For an initial nonnegative slope and independently established nonnegative contraction, an integrated excess stress lower bound E through K gives $b=\max(0,\kappa E-D)/2$ if the integrated absolute residual between $G_{19}$ and $\kappa T_{19}$ is at most D. Require the [area, entropy, stress and coverage checks](../../../../openRSI/clock/returns/RADAR.md#the-independent-source-prediction), independent coupling and matched exposure. The source need not have ended by K. The record number K only defines a window for the proposed measurement.

## Exact cutoffs for regular periods

For equal periods P and nondecreasing q, the samples U are convex and V are concave. Thus the largest $L_i$ occurs at the first or last interval. Choose
$$
 \rho_*=\frac{U_{m-1}-U_0}{V_m-V_1}.
$$
This makes the two extremes equal. For every interior upper bound $H_k$, the difference $\max(L_0,L_{m-1})-H_k$ is minimized at this same rate, since the two slopes straddle zero. The outer and adjacent upper bounds hold there directly. Testing every middle k is therefore sufficient as well as necessary.

The table uses the [marked receipt](../../../../openRSI/clock/returns/README.md#paid-comparisons) $K=42+2s$ at 19 as a possible cutoff for a source reading. N is the number of returns and $m=N-1$. Each critical $bP$ lies strictly between the displayed value and that value plus $10^{-10}$. The last column is the receipt starting the middle interval that excludes the larger value.

| N | K | Settings | Lower endpoint | Middle receipt |
|---:|---:|---:|---:|---:|
| 102 | 42 | 192 | 0.0011450991 | 59 |
| 102 | 46 | 32 | 0.0012442629 | 61 |
| 102 | 48 | 128 | 0.0013027630 | 62 |
| 102 | 56 | 192 | 0.0016195898 | 66 |
| 102 | 60 | 32 | 0.0018499331 | 68 |
| 102 | 64 | 128 | 0.0021561545 | 71 |
| 101 | 42 | 72 | 0.0011777302 | 59 |
| 101 | 50 | 72 | 0.0014138347 | 62 |
| 101 | 62 | 72 | 0.0020804763 | 69 |
| 101 | 76 | 72 | 0.0043469418 | 79 |

If the slope bound holds **from the first receipt**, the threshold is smaller. With $x=bP>0$ and $r=\exp x$, absorb constant factors into the rate. The two ends of interval i become $r^i+\rho/r^{i+1}$ and $r^{i+1}+\rho/r^i$. At $\rho_*=r^m$ the middle upper bound is smallest. The exact test is
$$
 \cosh((m-1)x/2)\le e^x\cosh(\delta x),
 \qquad \delta=0\text{ for odd }m,\quad 1/2\text{ for even }m .
$$
The positive cutoffs are within $10^{-10}$ above 0.0008002134 for 102 returns and 0.0008165487 for 101. These apply to 19 or 40 under the corresponding local hypotheses.

**Replay and control.** Run `python3 -IBS velocity.py`. The [reader](velocity.py) bounds the exponentials by rational intervals. For the example it excludes a last reading at $101.01549P$ with middle receipt 59. At $101.01550P$ it finds a single rate $\rho=1.04139515$ satisfying every bracket strictly on the limiting profile, in units with initial $F=1$. Thus all earlier returns can stand while only the last one is delayed. A supported relay at sufficiently small fixed transverse separation can instead return within every period because each period spans at least P in u when $F\ge1$. A failed free prediction can also point to a kick, clock error or a different geometry. The comparison separates the motion assignments only after the other premises are established.
