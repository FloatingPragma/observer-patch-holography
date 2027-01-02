# Which free probe gets its own echo first?

**2b · Conditional prediction.** Two free probes B and C leave the same event inside the [plane description](FLIGHTS.md#one-flight-equation). They identify successive pilot wavefronts everywhere on the patch. Their ordinal labels may be arbitrarily uneven. The test requires only that the same fronts are recognized in the same order. No proper clock is needed. For a version without any shared wavefront labels see the [three-probe comparison](ORDER.md#three-free-probes).

On one front after launch each sends a flash to the other. Reflect immediately. Suppose C receives B's flash on a **later** front than B receives C's. A flat plane fit predicts a tie of the two echoes by front. For $p=F''/F\ge0$, if there is positive profile anywhere from launch through the returns, **B gets its own echo on an earlier front**. Matching outgoing arrival fronts instead would give no test. A [strict control with four separate emissions](#a-test-with-no-instantaneous-reflector) removes the need for simultaneous triggers.

## Proof for a variable profile

Assume distinct transverse launch slopes, direct null contact and $F>0$, with $F(0)=1$ and arbitrary initial slope. Require that the probes and both returns lie in the patch. Use continuous profiles, or piecewise continuous profiles up to sets of measure zero. Let $G' = F^{-2}$, $G(0)=0$. Put $A=A_B$, $B_0=A_C$ in [the flight equation](FLIGHTS.md#one-flight-equation). In this proof write $B_0$ for the parameter and B for the observer. Take the common emission phase $u>0$. For subsequent phase $v$ use
$$
 x=G(u)(1/u-1/v),\qquad h(x)=G(u)/G(v).
$$
Thus $x$ increases and $h(0)=1$. With $S=FG$ the unit-derivative solution of $S''=p S$ from launch,
$$
 h'(x)=-(v/S(v))^2,\qquad
 v S'(v)-S(v)=\int_0^v t\,p(t) S(t)\,dt.
$$
Hence $h$ is decreasing and convex for $p\ge0$. It is strictly convex after any positive contribution to the integral.

Let $y>z>0$ denote the first arrival coordinates at C and B respectively. By monotonicity of the flight residual this order means $A>B_0$. Put $a=Ay$ and $b=B_0 z$. The first flights give
$$
 h(y)=B_0 y/(1+a),\qquad h(z)=A z/(1+b).
$$
The return coordinates at B and C solve respectively
$$
 h(x)=f_a(x)=\frac{a(x-y)}{x+a(x-y)},\qquad
 h(x)=f_b(x)=\frac{b(x-z)}{x+b(x-z)}
$$
on $x>y$ and $x>z$. These increasing functions cross at $\tau=(ay-bz)/(a-b)>y$, after which $f_a>f_b$.

Let $L$ be the decreasing line through the graph points at $z,y$. Set $E=(1+b)y-(1+a)z$. Substitution gives
$$
 \frac{1-h(z)}z-\frac{1-h(y)}y
 =\frac{(1+a+b)E}{yz(1+a)(1+b)},
$$
$$
 L(\tau)-f_a(\tau)=
 \frac{ab E\,[a(1+b)y^2-b(1+a)z^2]}
 {yz(1+a)(1+b)(a-b)[ay-bz+ab(y-z)]}.
$$
All factors apart from $E$ are positive. Convexity gives $E\ge0$, so $L(\tau)\ge f_a(\tau)=f_b(\tau)$. These line evaluations use no extension of the physical patch.

Before $y$ the earlier outgoing arrival cannot yet produce a return, since $f_b(y)<f_b(\tau)\le L(\tau)<h(y)$. Between $y$ and $\tau$, $h\ge L$, and the line lies above both increasing functions. Existence of both echoes now puts $\tau$ in range. A tie requires $E=0$ and $h(\tau)=L(\tau)$, hence linearity from zero to $\tau$. The integral identity forces zero profile from launch to that return. Otherwise the two returns come after $\tau$ with B first. For $p=0$ the line is exact and both returns coincide. For $p\le0$ the convexity and line inequalities reverse. Both roots then lie at or before $\tau$ and C wins strictly in the nonzero case. If $\tau$ is outside the patch, the existing roots are already earlier. These one-sided statements bound what a sign-changing profile could explain. They give no amplitude.

## A test with no instantaneous reflector

Use four actual sends. Let $f$ transfer a front from B to C and $g$ from C to B. Both increase. In the flat member $G(v)=v/(1+F'(0)v)$. In the variable $G$ the reciprocal difference $1/G(u)-1/G(v)$ equals $1/u-1/v$. The flight equation thus multiplies $G$ by a fixed positive factor per direction. The compositions $gf$ and $fg$ agree, even after any common increasing relabelling of the pilot.

For the following plan B's first emission is **later** than C's. C sends its second flash **after** B's first arrives, while B sends its second **before** C's first arrives. B's second send may be arranged in advance. In the flat description these three strict orders force the second arrival at B to be later than the second arrival at C, simply by multiplying the two factors. Compare that fourth order.

| Sender | Emission phase in the plan | Receipt phase at the other probe |
|---|---:|---:|
| B | 6.0004 | (6.5962, 6.5964) |
| C | 6.0000 | (6.4448, 6.4450) |
| C | 6.5968 | (7.1121, 7.1123) |
| B | 6.4445 | (7.1136, 7.1138) |

For $A=260$, $B_0=256$, $F=\cosh(\phi/8)$, [rational bounds](order.py) show the opposite last order. The example assumes the indicated launches and emission phases. The strict-order exclusion itself needs no numerical phase spacings, just reliable front comparisons. Finite errors changing an order leave the test unresolved. Unknown detector latency, curved pilot fronts outside the specified foliation and accelerated trajectories require independent controls. The archived sponsor records have no such free pair established.
