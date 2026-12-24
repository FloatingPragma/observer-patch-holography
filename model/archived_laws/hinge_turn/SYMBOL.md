# Why remember a direction?

[Prediction plan](PLAN.md) · [Rule and readings](README.md) · [Exact calculation](symbol.py)

**1 and 2a · OPH-09 and OPH-11.** We want to keep a signal whose frequency goes continuously to zero at the regular Hinge carrier. We also want to test for a second signal with a smooth nonzero minimum there. The [sum-channel constraint](../hinge_return/BANDS.md) excludes the second behaviour at that zero for a uniform linear finite memory whose external response commutes with every permutation of the three lanes. The cyclic order is available to each home. Does using that order alone suffice? The final law remains open.

## A static cyclic turn loses the low-frequency signal

Use the [regular Hinge chart](../hinge/packet_clock/FIELD.md) with its two alternating halves. Ask first for a fixed real linear operation on the three lanes that preserves squared norm, fixes an equal triple and treats cyclic relabellings equally. Its action on the plane of zero sum is a rotation. Indeed a reflection on this plane would reverse the cyclic turn. Every such matrix is circulant. One parametrization of the first row is

$$
(a,b,c)=\frac{(1-t^2, 2t(t+1), 2t(t-1))}{1+3t^2}
$$

including the limit at infinity. Here $a$ runs from $-1/3$ to $1$.

Write the two signed chart translations as $xX,yY$, where $X$ interchanges two components, $Y$ negates the second and $XY=-YX$. This follows by keeping the two parities of the horizontal coordinate, with the phase for one step split equally between them. The components describe translations. They supply no spin degree of freedom. The phases $x,y$ have unit modulus. After the alternating change of sign on the doubled lattice,

$$
s=-x^2-x^{-2}-y^2-y^{-2}+x^2/y^2+y^2/x^2.
$$

This is $2(\cos k_1+\cos k_2+\cos(k_1-k_2))$ for $e^{ik_1}=-x^2,e^{ik_2}=-y^2$. Thus $s+3=|1+e^{ik_1}+e^{ik_2}|^2$. Write $D=\operatorname{diag}(I,xX,yY)$ and let $R$ be the circulant acting on the lanes of either component. One full transfer on these twelve entries has blocks $0,DR,-D^{-1}R,0$. The overall sign on the two off-diagonal blocks can be exchanged by changing frame on one half.

The determinant of identity minus this transfer is

$$
4a^2\big[(s+3)(a-1)^2+(3a+1)(a+3)\big].
$$

For $a=0$ the matrix merely cycles the lanes. On the regular screen each lane follows a hexagon and returns after six deliveries with positive sign. Those phases do not disperse. Otherwise an eigenvalue at one requires $s=-3$ and $a=-1/3$. The latter gives the Hinge reflection. This argument excludes a new **static** rotation in the stated class.

## A memory constraint

Suppose a real linear local rule with finitely many memory coordinates commutes with a cyclic relabelling that acts on the memory too. Work in a uniform region. If that action is trivial, each lane-to-memory input uses only the sum. Each memory-to-lane contribution is equal on all lanes. Thus the response on the plane of zero sum is static. If the full update is orthogonal, that plane is isolated and its action is an orthogonal rotation.

In particular, suppose the steady response must equal Hinge but the changing response must distinguish the two cyclic senses. Then the memory must carry a nontrivial real representation of a turn of order three. A single real coordinate admits only the identity for such a turn. Two suffice for this distinction. Hinge Turn retains the plane of zero sum itself. This lower bound concerns this symmetry and steady response, without any claim of minimality over other rules.

## Dispersion of the two-coordinate rule

Use the same two chart halves and two translation components. In each of the four blocks add two independent coordinates of the memory, fixing the third by zero sum. For a temporal factor $\lambda$ put $c=(\lambda+\lambda^{-1})/2$. For one reversal per home the monic degree-twenty characteristic polynomial is

$$
P_s(\lambda)=\frac{\lambda^{10}}{1296}
\left[9(c-1)A(c)B(c)+(s+3)J(c)^2\right],
$$

$$
\begin{aligned}
A(c)&=48c^3-12c^2-25c+1,\\
B(c)&=3072c^6+768c^5-3840c^4-432c^3+1156c^2+16c-11,\\
J(c)&=32c^3+26c^2-43c+3 .
\end{aligned}
$$

**Why the finite calculation proves the identities.** The [matrix calculation](symbol.py) constructs every column by turning the difference and keeping the sum, independently of the integer packet implementation. In either determinant only two rows carry $x$ and two carry $x^{-1}$, and likewise for $y$. Multiplying by $x^2 y^2$ leaves degree at most four separately in $x,y$ on both sides. The check compares exact rational values for $x,y$ each from 1 to 5. These are interpolation points, never passed to a sphere. In the static determinant multiply also by $(1+3t^2)^{12}$, leaving degree at most 24 in $t$. The 25 values from $-12$ to 12 complete that check. Equality of polynomials gives the limiting reflection as well. In the dynamic case each comparison uses the full characteristic polynomial in $\lambda$.

## What the frequencies imply

Use $p^2=3-\sqrt{6-s}$ near the carrier $s=-3$, so $s+3=6p^2-p^4$. This is a scale in the prepared detector chart. Write $F(c)=9(c-1)A(c)B(c)$ and $G(c)=J(c)^2$. At $c=1$ the squared frequency $\omega^2$ has derivative $12G(1)/F'(1)=4/81$ with respect to $p^2$. This coefficient is identifiable from the measured polynomials. In particular for $P_{-3}=\sum_i z_i\lambda^i$ the derivative in $c$ of $\lambda^{-10}P_{-3}$ at 1 is $2\sum_{j=1}^{10}j^2z_{10+j}$. The change with $s$ at 1 is read by subtraction of the other two measured polynomials.

For each other root $c$ of $F$, the leading coefficient of $\omega^2-\arccos(c)^2$ is

$$
\frac{12G(c)}{F'(c)}\frac{\arccos c}{\sqrt{1-c^2}} .
$$

At a simple root this is a smooth branch in $p^2$. A positive coefficient gives a minimum. The use of principal phases and a common conversion for both signals is an explicit hypothesis.

| Interval for the cosine at the minimum | Coefficient relative to $4/81$ |
|---|---|
| $(0.7937,0.7938)$ | smaller |
| $(0.0936,0.0937)$ | smaller |
| $(-0.1046,-0.1045)$ | larger |
| $(-0.7033,-0.7032)$ | larger |

The [interval check](symbol.py) isolates nine sign changes apart from the root at one, exhausting the degree. It refines each rational interval and bounds $F'$ and $G$ by interval arithmetic. The remaining five roots have negative coefficient. For the two positive cosines in the table $2\cdot243G<F'$ and $\arccos(c)/\sqrt{1-c^2}\le\pi/2<2$. For the other two $243G>F'>0$ and the angle exceeds its sine. Thus none gives the same squared-frequency coefficient as the branch through zero. A common change of length or time unit cannot remove that ratio.

## Could a different transfer within the measurement errors remove the discrepancy?

Fix the spatial detector, linear conversion of units and principal phases. Consider any **real reciprocal monic recurrence of order twenty, affine in $s$, with a zero frequency at $s=-3$**. Assume its two exact training histories and the recorded ones are each within $10^{-12}$ of the same readings in normalized units. A triangle inequality and the [inverse bounds](README.md#resolution-of-the-predicted-readings) put the coefficient errors below $D=6\cdot10^{-8}$ in both training recurrences.

Divide the transfer by $\lambda^{10}$ and write it as $f(c)+(s+3)g(c)$, with nominal functions $F/1296$ and $G/1296$. Interpolation gives errors at most $2D$ per coefficient at the carrier and $D$ per coefficient in the slope with $s$. For $-1\le c\le1$ the powers at opposite exponents combine as $2\cos(j\arccos c)$. The cosine polynomial has absolute value at most one before doubling and derivative at most $j^2$ by $|\sin(jt)|\le j|\sin t|$. Thus the errors in $f,f',g$ are bounded by $40D,1540D,20D$ respectively, including the endpoints by continuity.

The [rational check](symbol.py) brackets each nominal nonzero phase root by twenty bisections, expands both ends by $10^{-5}$ within the starting interval and verifies that the two endpoint signs survive the error in $f$. Together with the assumed root at one, these nine roots exhaust the degree. On the enlarged intervals it adds the derivative and slope errors before comparing. At one, $242<f'(1)/g(1)<244$. At the two positive-cosine minima $f'>2\cdot244 g>0$. At the two negative-cosine minima $242g>f'>0$. The other five roots retain $g>0$ and $f'<0$. This gives the same separation for every transfer in this class. It does not exclude higher order laws, a different detector calibration, a small gap in the presumed zero or non-affine dependence on the spatial setting.

The determinant calculation concerns an extended regular chart. Only the finite predictions in the [receipts](README.md) concern actual observer readings on the two spheres. The tests establish no smooth continuum, proper clock conversion, scaling under refinement or persistent particle. Another carrier, response channel or frequency convention would require a new comparison.
