# Can a freely falling 8 meet both deadlines at 19?

**2a and 2b · OW-26 and OW-27 · Level-indexed repair v0.1, bounded Level 202, opening 1486.** On every one of 992 settings, 19 pays 8 on triple 3 and receives a payment back before triple 4. The same happens on triple 198 before 199. If 8 falls freely from early rest while 19 stays supported, these two facts limit the accumulated effect of a positive source measured at 19. No bound on registration waits, range, bearing or conversion of 8's clock is needed.

For example, suppose 19's triples have equal proper period P, and the positive pulse in the [plane description](RADAR.md) has ended by triple 152. Then the late slope b must satisfy **$bP<1/1080$**. At a larger independently calibrated strength, given the first return, 19 could predict that the second deadline must fail under the free motion hypothesis. The books would contradict that combination of premises.

The books settle the deadlines. They leave the calibration, the plane, the source and the motion assignment open. In particular the [supported fit](PLANE.md) keeps **both** observers supported. This comparison does not exclude that fit.

## Which events provide the deadlines?

Use the [paid triples and occurrence matching](README.md#paid-comparisons). At 19 take the last payment of each triple, the one to 8. At 8 every intake contains one such payment. Each response spends after the intake. If the response pays 19, match that transfer to the corresponding receipt there. This gives a chain from a named issue through the same relay to the registration. It uses only precedence and causal propagation, without requiring that an incoming tag be copied.

The [reader](deadline.py) checks the following on the original signed entries. A finite deadline means the return is registered after the corresponding issue and before the next triple. The final return on triple 200 has no next triple.

| Settings | Returns per book | With a finite deadline | First and last finite issue numbers |
|---|---:|---:|---|
| 384 + 64 + 256 | 102 | 101 | 3 and 198 |
| [288 shifted](MENU.md) | 101 | 100 | 3 and 198 |

Receipt $K=42+2s$ on 19's book is after triple $82+4s$ and before the next one, with $s\le17$. The proposed end by triple 152 leaves room after K. This order alone cannot establish when a physical exposure ended.

## A comparison on one clock

Use the plane $ds^2=F(u)^{-2}(-du\,dv+dx^2+dy^2)$, with $u=t-Z$, $v=t+Z$, early $F=1$ and $F\ge1$ throughout. Require the plane on the compared paths with causal signals, no shortcuts, and nonnegative waits. Set the supported 19 at $Z=0$. At each issue i let $u_i=v_i$ there, let $\tau_i$ be 19's proper reading and put $P_i=\tau_{i+1}-\tau_i>0$. Then $du/d\tau=F$. In proper-time integrals below F means $F(u(\tau))$.

Let 8 be one free observer, initially at rest in the same early frame at any position. Its [geodesic](RADAR.md#why-a-finite-echo-carries-the-past-pulse) has $v_8(u)=c+J(u)$ with $J'=1/F^2$. The unknown c includes its initial longitudinal position. Every future causal path is nondecreasing in both u and v, including oblique paths. Thus for a return between issues i and $i+1$, the event at 8 lies between the two endpoints in both coordinates. In particular
$$
 v_8(u_i)\le u_{i+1},\qquad v_8(u_{i+1})\ge u_i .
$$

Use the first inequality for 3 and the second for 198. Subtracting eliminates c. We obtain
$$
 u_{198}-u_4\le J(u_{199})-J(u_3),\qquad
 \boxed{\int_{\tau_4}^{\tau_{198}} (F-F^{-1})\,d\tau
 \le\int_{\tau_3}^{\tau_4}F^{-1}\,d\tau+
     \int_{\tau_{198}}^{\tau_{199}}F^{-1}\,d\tau
 \le P_3+P_{198}.}
$$
This works with **unequal periods** and variable registration and handling delays. The free trajectory has to remain the same across both comparisons, including the effects of intervening payments. A kick at 8 can break the implication.

## What an independent field measurement can predict

Write $G=G(U,U)$ for the Einstein tensor on 19's supported velocity. Put $q(\tau)=\log F(u(\tau))$. The [local contraction](RADAR.md#the-independent-source-prediction) gives
$$
 \dot q=F'(u),\qquad \ddot q=F F''=G/2 .
$$
Assume a continuously differentiable profile with piecewise continuous second derivatives and $G\ge0$ from early rest. Hence $q,\dot q\ge0$. Since $F-F^{-1}=2\sinh q\ge2q$, integrating twice gives, with $D=\tau_{198}-\tau_4$,
$$
 2q(\tau_4)D+\dot q(\tau_4)D^2+
 \frac12\int_{\tau_4}^{\tau_{198}}(\tau_{198}-s)^2 G(s)\,ds
 \le P_3+P_{198}.
$$
The integral weights an earlier pulse more heavily, even at equal integrated strength. No linear tail or fixed period enters this test.

For a finite prediction divide an observed portion into disjoint bins $[a_j,d_j]$ within that interval. On the same preparation let $T_j$ lower-bound the local excess stress $T(U,U)$ throughout bin j after detector and within-bin errors. Certify $|G-\kappa T(U,U)|\le\delta_j$ there with independently fixed $\kappa>0$, for example by the [three small-ball residuals](RADAR.md#the-independent-source-prediction) with errors extended over the bins. Then
$$
 \sum_j\frac{\max(0,\kappa T_j-\delta_j)}{6}
 [(\tau_{198}-a_j)^3-(\tau_{198}-d_j)^3]\le P_3+P_{198}.
$$
Use the smallest left side and largest allowed periods over the calibration uncertainties. Once this lower estimate exceeds the upper budget, a successful first return excludes a return on issue 198 by the proposed deadline, if the clock, free motion and other hypotheses persist. A point sample alone gives no bin bound. The payment count and the tag at K supply no stress measurement. An independently calibrated response is essential.

## A bound in periods

Suppose the periods equal P and $F'=b>0$ from issue 152 through 199, with the preceding nonnegative profile as above. Put $x=bP$. From 152 onward $q\ge b(\tau-\tau_{152})$. Just the last 46 periods on the left of the boxed inequality therefore cost at least $46^2 xP$ by the linear bound on $2\sinh q$. The final period contributes at most $P e^{-46x}$ on the right. Thus
$$
 2116x\le1+e^{-46x}\le1+\frac1{1+46x}.
$$
At $x=1/1080$ the left side already exceeds the right, and they move apart. Integrating the full $2\sinh q$ over those 46 periods gives the stronger necessary comparison
$$
 e^{46x}+e^{-47x}\le 2+x.
$$
The difference of the sides is strictly convex with value zero and negative derivative at zero. Its positive root lies between $1/1081$ and $1/1080$. The replay checks the signs with rational Taylor bounds. For an earlier certified tail starting at issue m between 4 and 198 replace 46 by $198-m$ and 47 by $199-m$.

The same b predicts a [free transverse echo](RADAR.md) in a separate apparatus extending over the same plane. For an early separation L measured in the same units, its interval ratio R must satisfy $R^{-1/4}-R^{1/4}<L/(1080P)$. This independent check uses the free pair, fixed reflector turnaround and finite return window specified there. Neither member of that pair is the supported 19.

## A check entirely on 8's clock

Use 8 itself as the observer A in the [three-direction comparison](../../../experiments/tidal_shape/registration/sky/README.md). Keep the equal periods at supported 19 and the positive pulse with tail by 152. At 8 let r and s be its own proper times of registering 19's payments numbered 3 and 198. Take three suitable late bearings of a separate, initially comoving, freely falling beacon. The sky comparison fits T, the additive origin for which $W=\tau_8-T=-1/(bF)$ in the tail. T is an extrapolated intercept. No one needs to reach that date.

Along free 8 set $Y=1/F$. Then $dY/d\tau_8=-F'(u)$, between $-b$ and zero from early rest through the linear tail. Hence $Y(r)\le b(T-r)$ by integrating to s and using $Y(s)=b(T-s)$. On corresponding phase intervals $d\tau_8=du/F^2=Y\,d\tau_{19}$. The two causal intervals place the phases of r and s between $u_3$ and $u_{199}$ in order. Since Y is nonincreasing, $s-r\le196P\,Y(r)$. Dividing these inequalities gives
$$
 \boxed{\frac{T-r}{s-r}\ge\frac1{196bP}>\frac{270}{49}.}
$$

**Keeping the earlier growth gives a stronger test.** The causal order gives $u_3\le u(r)\le u_4<u_{198}\le u(s)\le u_{199}$ even with arbitrary waits. Thus $194P\,Y(s)\le s-r\le196P\,Y(r)$. Keep the starting value $q_{152}=q(\tau_{152})$ when integrating $2q$ over the last 46 periods. We get
$$
 92q_{152}+2116x\le2,\qquad
 -\log Y(s)\le q_{152}+47x\le 1/46+24x .
$$
Since $Y(s)=b(T-s)$, $Y(r)\le1$ and $x<1/1080$, it follows that
$$
 \boxed{\frac{T-r}{s-r}=1+\frac{Y(s)}{b(s-r)}
 > 1+\frac{1080}{196}\left(1-\frac1{46}-\frac{24}{1080}\right)
 =\frac{7064}{1127}>\frac{25}{4}.}
$$
Here $e^{-a}\ge1-a$ was used for the lower bound. This simple threshold need not be optimal. For example an inferred $T-r$ of 1200 ticks at $s-r=195$ passes the first comparison but fails this one. These are supplied scale checks.

Both the unit and origin of 8's clock cancel. This needs no measured conversion to 19's clock. It still needs the period hypothesis at 19, free motion throughout at 8 and the direction and window checks of the sky fit. With uncertain readings retain every admissible sky solution and interval. An upper bound at or below $25/4$ for all of them would exclude the joint account. The archive supplies neither proper dates nor bearings. The replay changes the unit and origin on synthetic readings, retaining all three decisions on the weaker and stronger comparisons.

## What is sharp and how to test motion

For the **deadline comparisons alone**, let transverse separation be zero and allow instantaneous direct replies. A free path can visit the causal interval of issue i exactly when
$$
 c\in[u_i-J(u_{i+1}),\,u_{i+1}-J(u_i)] .
$$
Indeed on $[u_i,u_{i+1}]$ its increasing v must take some value in that same interval. With zero transverse separation this is also sufficient for a causal visit and return. Both endpoints of these c intervals are nondecreasing in i for constant P, since $du/d\tau=F\ge1$ and $dJ/d\tau=1/F\le1$. Thus the first and last finite deadlines decide intersection for **all** the finite deadlines. The first inequality in the box is exactly that intersection test. Use closed deadlines for non-strict clock comparisons. Strict slack allows strictly interior visits and returns. This construction fits just the selected causal intervals with a free choice of initial position. It makes no assertion about the remaining payments, initial range, tag or final unbounded return.

* **Independent motion check.** Verify early relative rest and monitor a calibrated accelerometer at 8 through the exposure and the returns. A geodesic reads zero. A supported observer at fixed spatial coordinates has $a^Z=F F'$ and proper acceleration $|F'|$, giving b in the tail. A passing kick between samples requires a coverage or impulse bound. A small reading alone need not separate the alternatives at finite resolution.
* **Controls.** In a flat blank a free relay within longitudinal distance $P/2$ can meet every closed deadline with immediate replies. At any positive slope a supported relay sufficiently close can also meet the deadlines, since a direct optical round trip of chart length at most P fits in a period. A violation therefore tests the joint assignment of clock, source, geometry and motion. It cannot by itself identify curvature.

Run `python3 -IBS deadline.py` here. It checks the signed histories, the intersection calculation, the two threshold signs, the bin weights and the sky comparison. The calculations on prescribed profiles are controls. The earliest missing physical comparison is independent timing at 19 together with a test of free motion at 8.
