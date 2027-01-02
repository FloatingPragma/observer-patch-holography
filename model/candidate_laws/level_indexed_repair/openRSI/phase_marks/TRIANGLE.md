# The sign from a triangle with one longitudinal side

**2b · Conditional prediction for a different launch from the [triangle in ORDER](ORDER.md#three-free-probes).**
Three probes B, C and D leave the same event. In D's rest frame at that event C moves along the pilot's direction of propagation. B has a nonzero transverse component. No value of a speed, frequency, or initial slope is used. Use the free probes, direct light paths and positive plane patch of [FLIGHTS](FLIGHTS.md#one-flight-equation). All flashes occur after launch in the common patch. Allow variable $p$ with $F>0$, $F'$ locally absolutely continuous and $F''=pF$ almost everywhere. No matching of pilot fronts after launch is required.

The two routes are $+ = B,C,D,B$ and $- = B,D,C,B$. The measured verdict uses six strict local orders from ORDER. In a reversal the winning route starts **later** at B, every intermediate observer on it emits **after** the incoming receipt, both intermediate emissions on the losing route occur **before** their incoming receipts, and the winner reaches B **earlier**. The prearranged early emissions are independent flashes.

* With the short-loop control **before** the triangle, a nonnegative profile forbids a minus reversal. With the minus route sent later and both intermediate orders against it, B must receive it later. This is a prediction of the sixth order from the first five.
* With the same control **after** the triangle, a nonpositive profile forbids a plus reversal. A plus reversal then proves $p>0$ somewhere. A minus reversal with the early control proves $p<0$ somewhere. The sign deduction allows profiles of mixed sign. The interval runs from launch through the last comparison used, including the late control where applicable. With discontinuous profiles read “somewhere” as a set of positive measure.
* For ideal simultaneous emissions at B and prompt relays, a nonnegative profile with the early control gives plus first, strictly if there is any positive contribution since launch through the returns. With the late control a nonpositive profile gives minus first on the corresponding condition. A flat profile ties without either control. The strict-order vetoes in the first two statements do not require simultaneity or prompt relays.

These are separate sufficient protocols. An approximate tie does not certify flatness. The quantity inferred is a sign in the supplied plane description. The assignment of a source to that sign and every magnitude calibration are separate.

## Short-loop control

At D, compare **four** successive D–B–D circuits with one D–C–D circuit. The four circuits must fit inside the single one. D starts them later, B and D always emit after each relay receipt, C emits its prearranged return before the D–C receipt, and the fourth B return reaches D before C's return. For prompt relays both trains may start together, still requiring a strict finish. For an early control D reports completion and B receives the signal before either triangle emission at B. For a late control B sends a signal after both triangle receipts and D receives it before starting either circuit. Thus these comparisons also require only local order. The controls may be omitted given the quantitative launch and profile bound below.

## Flight ratios

Use $q=G(\phi)>0$ as an increasing label in the proof only. Normalize the three $c_i^{-2}$ by the value at D, writing them as $\beta,M,1$ at B,C,D respectively, $M>1$. Divide $|P_B-P_D|^2=|P_B-P_C|^2$ by the same value to obtain $d>0$. Here $P_C=P_D$ by the launch condition. The C to D ray multiplies $q$ by $M$, and the D to C ray preserves $q$. Indeed the zero transverse separation in slopes leaves two longitudinal null directions, equal phase and equal $c_i^{-2}G$. The former is future-directed from D to C and the latter from C to D. Equal phase on the former leg occurs at distinct events.

Set $X(q)=-1/q$, $L(q)=-1/\phi(q)$, $S=FG$, and
$$
 m=\phi/S,\qquad
 W(u,v)=\frac{X(v)-X(u)}{L(v)-L(u)} .
$$
Differentiation gives
$$
 \frac{dL}{dX}=m^{-2},\qquad
 \frac{dm}{dX}=S-\phi S'=-\int_0^\phi t p(t) S(t)\,dt .
$$
For $p\ge0$, $m$ is nonincreasing and concave in $X$. For $p\le0$ it is nondecreasing and convex. $W$ is the inverse average of $m^{-2}$ over the interval in $X$, so it lies between the endpoint values of $m^2$ and changes monotonically in both endpoints in the same sense as $m$.

Define for $i=C,D$ with $a_C=M$, $a_D=1$,
$$
 H_i(w)=\operatorname{arcosh}\frac{a_i+\beta+dw}{2\sqrt{a_i\beta}}.
$$
The B-to-$i$ and $i$-to-B flights from $u$ to $v$ satisfy, respectively,
$$
 \log(v/u)=H_i(W(u,v))\ \pm\ \tfrac12\log(\beta/a_i).
$$
This follows by multiplying the flight equation by $X(v)-X(u)$, giving $dw=(a_i v-\beta u)(1/u-1/v)$ for the outgoing flight. The future root is the larger one. For the reverse direction exchange the two constants in this product. At $v/u=1$ the product vanishes, below $dw$, so the two roots straddle one. At a proposed later label $v>u$, the left side of the log formula exceeds the right side exactly when the flight has already arrived. This sign test holds even if no later receipt lies in the patch, since the smaller quadratic root is below one.

## What the control bounds

For a nonnegative profile let $w_*$ be the value of $m^2$ at B's first triangle emission. For a nonpositive profile take it at the later of B's returns. Set
$$
 R=e^{2H_D(w_*)}>1 .
$$
In the applicable control each B link has $W\ge w_*$. Thus each D–B–D round trip multiplies $q$ by at least $R$ even before allowing waits. The earlier-started D–C–D circuit multiplies it by at most $M$. The control implies $M>R^4$. It is enough to assume this bound directly. In particular for nonnegative profiles $m\le1$, so a launch with $M>e^{8H_D(1)}$ works regardless of the profile. For example $\beta=1,d=1/64,M=4$ satisfies it.

On the triangle's intervals $W\le w_*$ and $\max(\beta,1/\beta)\le R$. By differentiation
$$
 H'_i(w)=\frac{d}{\sqrt{(a_i-\beta)^2+2d(a_i+\beta)w+d^2w^2}} .
$$
Hence $H'_C\le d/(M-R)$ and $H'_D\ge d/(R-1)$. The second denominator is bounded above by $2\sqrt\beta\sinh H_D(w_*)\le R-1$.

## Comparing the two routes

Start both ideal paths at B's earlier emission $q$. Call the direct B-to-C and B-to-D receipts $r,s$. These exist even when one actual emission was later, by strict monotonicity of each transfer and the divergence at equal phases. Then
$$
 q<r<s<k=Mr .
$$
Indeed C has the larger $a_i$, and $(Mr-\beta q)(L(r)-L(q))=(s-\beta q)(L(s)-L(q))=d$ forces $Mr>s$. The prompt plus path sends back from D at $k$ and the prompt minus path from C at $s$.

For a proposed reversal, choose as $V$ the **prompt winning receipt** at B, computed from the earlier start $q$. It exists no later than the actual winning receipt. It is strictly before the prompt losing receipt, or the losing ray has not returned by $V$. This remains so if the measured last receipts tie while all five preceding orders are strict. For the ideal simultaneous and prompt variant, a hypothesized tie instead gives equality. This follows by monotonicity along each path and by the strict relay orders. For a plus win we have $V>k$. For a minus win under $p\ge0$ we also have $V>k$. To see this, $W(q,r)\ge W(q,s)$ implies
$$
 (Mr-\beta q)(1/q-1/r)\ge(s-\beta q)(1/q-1/s).
$$
If $\beta>1$ and $s\le\beta r$, the right side is at most $(r-q)(\beta r-q)/(qr)$, smaller than the left since $M>2\beta-1$. Thus $s>\beta r$, also immediate for $\beta\le1$. The C-to-B return requires $\beta V>Ms$, as needed.

Write
$$
 W_1=W(q,r),\quad W_2=W(q,s),\quad W_3=W(s,V),\quad W_4=W(k,V).
$$
They are ordered decreasingly for nonnegative profiles, increasingly for nonpositive ones, with ties allowed. For example for a minus winner, $\log(V/q)$ equals $H_D(W_2)+H_C(W_3)+\tfrac12\log M$ and is strictly smaller than $H_C(W_1)+H_D(W_4)+\tfrac12\log M$ because the plus ray is still out. For a plus winner exchange equality and inequality. The log formulas compared at $V$ have the same additive constant $\tfrac12\log M$ around both routes. A minus win in the first case, or a plus win in the second, therefore requires
$$
 |H_C(W_1)-H_C(W_3)| > |H_D(W_2)-H_D(W_4)| .
$$

To bound the left side put $J=(X(k)-X(q))/(X(k)-X(s))$. From $s/q=\sqrt\beta\exp H_D(W_2)\le R$ and $k/q>M$,
$$
 J\le \frac{R(M-1)}{M-R}.
$$
Concavity in the decreasing case and convexity in the increasing case give
$$
 |m(q)-m(s)|\le (J-1)|m(s)-m(k)|.
$$
Squaring the endpoint values gives
$$
 |m(q)^2-m(s)^2|\le(J^2-1)|m(s)^2-m(k)^2| .
$$
Indeed $m(q)+m(s)\le(J+1)(m(s)+m(k))$ in either case. Using the endpoint bounds for $W$ and the ordering yields
$$
 |W_1-W_3|\le J^2|W_2-W_4|.
$$
But
$$
 (R-1)J^2<M-R ,
$$
since $(M-R)^3/(M-1)^2$ increases in $M>R$ and at $M=R^4$ the required difference after dividing by $R^2(R-1)^3$ is
$R(R^2+R+1)^3-(R^3+R^2+R+1)^2>0$.
For $u=R-1$ the last polynomial has ascending coefficients $11,60,121,133,89,37,9,1$. The derivative bounds contradict the required strict inequality, including the case of zero variation. The same argument excludes a tie whenever $W_2\ne W_4$. For prompt paths a tie with $W_2=W_4$ forces constant $m$ from $q$ through the return by monotonicity. The integral identity forces zero profile since launch, up to null sets.

## Limits

No reciprocal pilot timing or matching after launch enters either protocol. The longitudinal alignment and orientation at launch do matter. A reciprocal trial with one D-to-C arrival on its emission front would also identify this special longitudinal side within the model. An unresolved near-coincidence does not suffice. Swapping C and D with no orientation information swaps the two orders. The proof does not assign a sign to the numerical triangle of ORDER, which uses three distinct transverse slopes. Independent free motion, direct light paths, the actual ordering of physical emission and arrival, and the plane form of the description must all be tested. A trajectory driven by a motor in flat space can imitate the same cones. Delays, uncertain orders and the absence of a control result leave the sign unresolved.

## Exact synthetic checks

Run [the exact checks](tri.py) with `python3 -IBS tri.py`. At $M=4,\beta=1,d=1/64$ both early and late controls pass in two separate preparations. The script checks strict relay orders and the extra completion signals. These labels are used only to construct examples.

| Profile | Label in this example | Plus emissions | Minus emissions | Plus receipt | Minus receipt |
|---|---|---|---|---|---|
| $F=(1-\phi/8)^2$ | $\phi$ | 1.0001, 1.00415, 2.44175 | 1, 1.0988, 1.0987 | 2.58942647 | 2.59463878 |
| $F=(1-\phi/10)^{1/3}$ | $q$ | 1, 1.00519, 4.02075 | 1.00001, 1.13314, 1.13315 | 4.56024234 | 4.55626603 |

The last two columns are rounded down, with errors below $10^{-8}$. The profiles have $p=2/(8-\phi)^2$ and $p=-2/[9(10-\phi)^2]$ respectively. In the second case $\phi=10[1-(1-q/30)^3]$, so both examples use rational comparisons. Exchanging C and D in just the second example reproduces the six local triangle inequalities of the first with opposite sign of $p$. This is a concrete obstruction to inferring a sign from those six orders with unrestricted launch.
