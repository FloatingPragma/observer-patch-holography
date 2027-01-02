# Can two pulse trains tell the sources apart?

**2b · OW-26 and OW-27 · conditional on opening 1486.** Send two pulses
from 8 to 19 and another pair from 23 to 40. Let U and V be the
respective arrival intervals divided by the launch intervals in matched
proper units. Each train needs a direct stationary path, equal propagation
delays and no unknown waits. Use independent clocks. **If neither rate
is one, their departures from one test the sign of the mass change.**
There are no such pulse measurements in the signed books.

## Which intervals can be compared?

Use the [complete blocks](CYCLES.md) of 104 consecutive purchases and
the same clock and band assumptions. Choose one priority. The totals
obey $N_8=3N_{19}$ and $N_{23}=3N_{40}$. The [replay](twin_rates.py)
checks both identities on every [recorded block](cycles.json.gz).
For X = 2, 3, 4, 317, 723 only **14, 7, 0, 0, 0** individual laps
respectively have both identities, at either priority.

Suppose matched block durations have ratios given by $c_i\sqrt{N_i}$
with fixed station gains. Use one stationary spherical vacuum
description over each block with common fixed radii and $\lambda$
across purchases. The predicted rates
$U=c_{19}/(\sqrt3 c_8)$ and $V=c_{40}/(\sqrt3 c_{23})$ are constant
across purchases. A train anywhere within the stationary block must give
the same rates. Applying the count conversion to each lap would be an
additional, generally inconsistent assumption.

## A test without a mass baseline

In the observers' fitted description write $P(r)=r-\lambda r^3$,
$m=2M$ and $F_i^2=(P_i-m)/r_i>0$. The [train relation](BEARINGS.md)
gives $U=F_{19}/F_8$ and $V=F_{40}/F_{23}$. Constancy at two distinct
masses forces $P_8=P_{19}$ and $P_{23}=P_{40}$ by cross multiplication.
Thus $U^2=r_8/r_{19}$ and $V^2=r_{23}/r_{40}$.

For two distinct radii with equal P, subtraction gives
$\lambda(r_i^2+r_i r_j+r_j^2)=1$. In particular $\lambda>0$.
Define

$$
 q=\max(U^2,U^{-2}),\quad p=\max(V^2,V^{-2}),\qquad
 g(q)=\frac{q(1+q)}{(1+q+q^2)^{3/2}} .
$$

If $q,p>1$, then $\sqrt\lambda P_{19}=g(q)$ and
$\sqrt\lambda P_{40}=g(p)$. The function decreases strictly above one.
The block ratio $N_{19}/N_{40}$ increases with X, so
$(P_{19}-m)/(P_{40}-m)$ must increase too. Its derivative in m has
the sign of $P_{19}-P_{40}$. Consequently

* $q<p$ requires increasing mass, consistent in sign with $f_3$.
* $q>p$ requires decreasing mass, consistent in sign with $f_{10}$.
* $q=p>1$ excludes both. Equal gains at all four stations would give
  $q=p=3$ and fail. A unit rate within either pair means equal radii
  there, so this two-pair inversion no longer applies.

## Sharp bounds for the two proposals

Require mass changes proportional to changes of the indicated fraction
with a fixed positive conversion, and nonnegative mass over the full
scan including X = 0 and 1040. Write H and L for the higher and lower
of the two P values. Then

$$
 1< H/L=\frac{\max(g(q),g(p))}{\min(g(q),g(p))}
 \le \frac{220}{27}.
$$

Equality on the right means zero mass at zero source fraction. In that
case at least one of $U,1/U,V,1/V$ exceeds **4.53919**. Indeed the
root of $g(w^2)=27g(1)/220$ lies between 4.53919 and 4.53920.
This gives a separate bearing test. Include the reverse directions too.
For an oblique train, arrival sine divided by launch sine equals the
cube of its rate ratio. Hence on at least one of the four directed links
any received direct ray must have launch sine below **0.0107**.

**Derivation and attainability.** Put $z=(X-520)/520$, $y=z$ for
$f_3$ or $y=-z$ for $f_{10}$. Let $a=5/13$, $b=145/338$. Write each
count as $N_i(0)(1+s_i y)$ with zero denoting balance. The slopes run
from $-a$ to $a$. The [fraction formula](CYCLES.md#which-source-can-fit)
gives $m=m_0+k y/(1+b y)$ for $k>0$. Matching duration ratios requires

$$
 P_i-m_0=\frac{k}{b-s_i}.
$$

Indeed $(1+b y)(P_i-m)$ is affine in y and must have the same ratios
to the other rows as the gain-adjusted counts. Two nonproportional
affine rows force a constant common multiplier. Comparing slopes gives
the equation. At $y=-1$ it gives
$(H-m_{\min})/(L-m_{\min})=(b+a)(1-a)/((b-a)(1+a))=220/27$,
which yields the bound.

Conversely choose any allowed nonunit rates and fix a positive
$\lambda$. Each pair of roots is determined by its radius ratio and
the subtraction identity above. Solve the displayed equation at
$s_i=\pm a$ for $k,m_0$. The bound gives $m_{\min}\ge0$. Every
$P_i-m=(P_i-m_0)(1+s_i y)/(1+b y)$ is positive. Each intermediate
P has a radius between 19 and 40 by continuity. Concavity keeps the
entire band spanning **all eight** stations static. Fix the gains by
matching at balance. Small nonzero angular separations permit direct
trains between distinct radii on every setting by the
[optical integral](BEARINGS.md#why-the-gaps-cannot-be-widened).
The band must extend beyond at least one endpoint. The smaller endpoint
P cannot recur strictly between 19 and 40.

Run `python3 -IBS twin_rates.py` for the count checks and synthetic
examples in both radial orders. The test concerns rate ratios. A
successful reading alone would establish neither an energy scale nor G.
