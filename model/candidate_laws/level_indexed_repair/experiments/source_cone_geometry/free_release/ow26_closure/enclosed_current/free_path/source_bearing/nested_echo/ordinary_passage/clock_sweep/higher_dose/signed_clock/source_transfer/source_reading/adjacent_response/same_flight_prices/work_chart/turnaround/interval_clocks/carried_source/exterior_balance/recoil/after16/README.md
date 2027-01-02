# What can accelerate 16 before its next dispatch?

**2a and 2b · OW-26/27 · bounded Level 202, seed 1477.** The [earlier comparison](../pilots/README.md) allows an imposed boost at 16 after its first reunion. The signed tickets identify two occasions for a returning unit to give 16 a push. Can those contacts alone account for receipt 33[111]?

**Conditional answer.** Suppose neither excursion returns more kinetic energy than it took away, as measured in the frame of 16 immediately after the initial launch. For equal initial resident masses $H$ at 16 and 33, the receipt then requires both

$$
H>4+\sqrt{17}\quad\text{and}\quad t_5>2(t_1+t_2)+t_3 .
$$

Mass is in units of the travelling mass. The $t_i$ are 16's five successive proper durations from [175] to [180]. The mass bound uses no individual gap prices. The earlier illustrative prices fail the second test at **every** equal mass. This excludes a family of collision accounts. The work and timing assumptions remain open.

## Which contacts could supply the push?

On all ten purchases at 7, observer 16 receives from 33 at [175], sends to 7, receives from 7, sends to 29, receives from 29 and sends to 33 at [180]. That reaches 33 at [111]. The first excursion passes through 7, 18, 7, 0 and 7. The parked trial at first12 also visits 3, 10, 3, 0, 5 and 0 after the first visit to 0. The second excursion uses just 29[211→212]. Each ticket moving one work unit leaves its kinetic energy undetermined.

Keep the [pilot and launch assumptions](../pilots/README.md#proof-and-quantitative-alternatives), including initial comotion, radar range $D$ carried to dispatch, and the earlier durations repeated at 33 and 16. Thus $\tau=2D+\sigma$ where $\tau$ is 33[110→111] and $\sigma=\sum_i t_i$ is 16[175→180]. Use $c=1$. Require the following additional local conditions.

* At 16, conserve four-momentum at each encounter, carry the received unit as a coasting compound until dispatch and coast between dispatch and the next receipt. Resident mass always remains at least its original $L$, with one unit sent and one received each time. Allow arbitrary directions. No other carrier exchanges momentum with 16. Its clock follows the compound during storage.
* In the frame $W$ where 16 rests between [174] and [175], the unit at [177] has at most the energy of the unit at [176], and likewise [179] versus [178]. This places no rest or motion condition on the other observers. It is a separate energy test on **each** excursion.

## How fast must 16 move?

In $W$, the reply from 33 has three-momentum $-p\mathbf n$, rapidity $b>0$, $q=e^b$, $p=\sinh b$, energy $\gamma=\cosh b$. For any four-velocity write $u$ for its spatial component along $\mathbf n$. Its time component minus $u$ is at least $f(u)=\sqrt{1+u^2}-u$, a decreasing convex function. Let $\bar u$ be the proper-time mean at 16 over the five gaps.

For the remnant at 33 let $\chi$ be that time component minus $u$. The earlier causal bound gives $\chi\tau\ge 2Dq^2/(q^2-1)+J$ where $J\ge\sigma f(\bar u)$ by convexity. Since $\chi<1$, this requires $\chi>f(\bar u)$.

To sharpen the upper bound on $\chi$, use the earlier notation $C=P+HA$ for target storage momentum, $Q$ for the reply and $\eta$ for the outward rapidity in $W$. Conservation and the minimum remnant mass at 33 give $C\cdot Q\le 1+H P\cdot A\le1+H\cosh\eta$. The pilot projection gives $\mathbf n\cdot\mathbf C\ge\sinh\eta$ and $C^0\ge\cosh\eta+H$. Thus

$$
1+H\cosh\eta\ \ge\ \cosh(\eta+b)+H\cosh b.
$$

It follows that $\eta>b$ and, writing $z=e^\eta$, that $H\ge(zq-1)/(z-q)>q$. Consequently

$$
\chi\le (H+1/z-q)/H\le T=\frac{q(H-q)}{Hq-1},\qquad
\bar u>\frac{1/T-T}{2}
=p\left(\frac1{H-q}+\frac1{H-1/q}\right)>\frac{2p}{H-1}.
$$

The last inequality uses $q+1/q>2$. This is required even when 16 recoils on launching and 33 waits before replying.

For unequal masses a useful weaker test follows immediately. The two energy comparisons bound the kinetic energy of 16, alone or as a compound, by $\gamma-1$ in each gap. Hence $|\bar u|\le\sinh(\operatorname{acosh}(1+(\gamma-1)/L))$. Comparing to $(1/T-T)/2$ gives $(Hq-1)(H-q)>L(q+1)^2$. The left side is $q(H-1)^2-H(q-1)^2$, so **$H>1+2\sqrt L$**.

## What can the two returns provide?

Take $L=H$. Every exchanged unit has momentum magnitude at most $p$ by conservation, the resident mass floor and the two energy comparisons. The initial compound starts with projection $-p$. Subtract an outgoing momentum at each dispatch and add an incoming one at each receipt. The five upper bounds on the spatial four-velocity of 16 follow by dividing positive momentum bounds by minimum mass.

| Gap at 16 | Carrier of the clock | Upper bound on $u$ |
|---|---|---|
| 175→176 | Compound | $0$ |
| 176→177 | Resident | $0$ |
| 177→178 | Compound | $p/(H+1)$ |
| 178→179 | Resident | $2p/H$ |
| 179→180 | Compound | $3p/(H+1)$ |

Only the last gap can exceed $2p/(H-1)$. This already requires $H>5$. Bounding the five entries more generously by $(p/H)(0,0,1,2,3)$ and taking the weighted mean gives the stated last-gap test.

Finally let $a$ be the momentum magnitude dispatched at [178] and $r$ that of the resident left behind. With $e=\sqrt{1+a^2}$, conservation gives
$$
r^2\le(H+\gamma-e)^2-H^2
=(p^2-a^2)\frac{2H+\gamma-e}{\gamma+e}
\le H(p^2-a^2).
$$
The projection of that resident's momentum is also at most $p+a$. Since the unit returning at [179] has magnitude at most $a$, the final compound's projection is bounded by
$$
a+\min\{p+a,\sqrt{H(p^2-a^2)}\}.
$$
The branches cross at $a_*=p(H-1)/(H+1)$. The first increases up to the crossing. The second decreases thereafter since $Ha_* /(p+a_*)=(H-1)/2>1$. Thus $u$ in that last gap is at most $(p+2a_*)/(H+1)=p(3H-1)/(H+1)^2$. Exceeding $2p/(H-1)$ requires $H^2-8H-1>0$, as claimed.

## Controls and next reading

Run `python3 -IBS read.py` here. The [reader](read.py) reuses the archived ticket decoder and checks the paths, price comparisons and numerical controls. The inequalities above are analytic.

* Both trial tables pass 46 earlier direct contacts and 274 causal bounds with $D=12$, $\tau=45$, $\sigma=21$. The pilot table gives gaps $(1,1,17,1,1)$. A second positive closing-triple table gives $(1,1,1,1,17)$ and passes the last-gap test. It only tests the freedom of the earlier prices. No full collision fit is claimed.
* The pilot's imposed speed $5/13$ at $H=6633/101$ gives $u=5/12$, above even $3p/H$ in that example. Its kinematic escape therefore needs an additional input.

Check the energy pairs [176,177] and [178,179] independently in the same launcher's frame, or measure 16's last storage duration against its first three. Either excursion can import energy if the comparison fails. Agreement of work counts cannot supply it. This test concerns the resident at 33 and leaves the gravitational source at 12, free fall and clock shifts open.
