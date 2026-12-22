# Does the later launch tell observer 8 anything about gravity?

**[Two adjacent windows](../windows/BOUNDS.md)** give a stronger
conditional inequality on six fresh openings. The [fifth-write
test](../windows/COMPOSE.md) exposes a limit of identifying a
loop response with causal reach. The [clock comparison](../windows/CLOCKS.md)
shows why homogeneity matters to the geometric conclusion.

**An empty inertial interior fits the opening. It misses the later
arrival.** The conclusion applies to comoving stations on a geodesic
sphere in a 3+1D homogeneous isotropic chart with direct light travel.
If the first local loop response marks emission, the three trips also
bound the average comoving Einstein component in that chart. Dating
emission one period earlier removes that bound.

[Settlements and controls](README.md) · [Comparison by opening](budget.json) ·
[Calculation](budget.py) · [Finite inequalities in Lean](Budget.lean) ·
[Exact numerical enclosures](test_refinement.py)

## 2a · Three arrivals at a single detector

Use the four channels at vertex 12 of observer 8's own face. A
change means maximum absolute difference above $10^{-10}$ against
the matched control. Home 8 also needs the source addresses and
origin readings delivered at seal. Set the first loop read to time
0 and take one active period as the unit. All times below label
origin readings. Interpret the recorder period $\gamma=\pi/(6\log 3)$
as a proper clock period, with light speed one.

| Trip | Nearest angle in the supplied frame | Source read | First change at 12 |
| --- | ---: | ---: | ---: |
| Opening shift on 23 | $B=3\pi/5$ | 0 | 3 |
| Opening shift on 10 | $C=\pi-\arctan(2)/2$ | 0 | 5 |
| Transfer changed on write three | $S=\pi/5$ | 3 | 4 |

The late contacts with all three trips on the same opening are 69
on 202612904, 77 on 202612906, and 64 and 68 on 202612907. Both
signs of each opening shift give the table. The same comparisons
pass at $10^{-12}$. At $10^{-8}$ none of the complete triples pass.
In each long trip the actual loop reports are bitwise identical through
time 4. Converting absence of a detectable change into a lower bound
on travel time assumes visibility of the first arrival.

Exactly one gain changes at write three. All loops agree through
that write. Only the two source loops differ on four. At four no
gain incident on 12 changes in the retained trials. The [link
step](../../../unison_loom/connection.py) uses each edge's own gain
and the loops on that edge. An altered gain elsewhere on four can
first affect a loop containing that edge on five. It cannot account
for the fifth reading at 12. That reading changes by at least 0.016.
[Two trials](README.md#which-late-pulses-are-isolated) with direct
gain changes are retained as failed controls.

## 2b · What the geometric reading supplies

Assume a common metric across preparations, comoving stations,
synchronized proper ticks, fixed angular placement and identical
propagation for the opening and the later current. Each source
illuminates both endpoints. The detector sees the prompt first
arrival along the shortest interior path. The optical budget for
$ds^2=-dt^2+a(t)^2d\Sigma_k^2$ is

$$
 Q(i,j)=\int_i^j \frac{dt}{a(t)} .
$$

In a unit positive-curvature spatial metric with stations at radial
coordinate $\chi$ put $\rho=\sin\chi$. At angular separation $A$
the distance is $D(A)=2\arcsin(\rho\sin(A/2))$. In a flat space
use $2r\sin(A/2)$. In a unit hyperbolic space use
$2\operatorname{asinh}(u\sin(A/2))$, $u=\sinh\chi$. These are the
space form cosine laws.

The receiver can place itself at the origin. Given three-sphere
points $P_v=(\rho n_v,\sqrt{1-\rho^2})$ and $o=P_{12}$, the local
range is $a(t)\arccos(o\cdot P_v)$ and the bearing is the normalized
projection of $P_v$ orthogonal to $o$. These bearings span a
three-dimensional tangent space for the chosen non-equatorial
placement. Independent depth measurements have yet to select it.

If loop emission is calibrated at the source read, disjoint windows give

$$
 D(B)\le Q(0,3),\qquad D(S)\le Q(3,4),\qquad Q(0,4)<D(C).
$$

Hence **$D(B)+D(S)<D(C)$ for any positive scale history**. Write
$b,s,c_0$ for the sines of the three half angles in the order
$B,S,C$. Since $b+s>c_0$, both flat and hyperbolic space fail.
The function asinh is increasing, concave and vanishes at zero,
hence subadditive.

In the positive case take the sine of half the angle sum. This gives

$$
 b\sqrt{1-\rho^2s^2}+s\sqrt{1-\rho^2 b^2}<c_0 .
$$

The left side decreases strictly. Equality requires
$\rho\simeq0.97356163$. For a conservative certificate use
$\rho>0.9735$. The two distances then exceed 1.813 and 0.611.
The [tests](test_refinement.py) bound the radicals by squaring
rational endpoints and bound sine above by its degree-nine Taylor
polynomial on the two relevant intervals.

In a 3+1D FLRW metric with $k=+1$ the comoving Einstein component is
$G_{\hat0\hat0}=3[(\dot a/a)^2+1/a^2]$
([Tong, equation 4.212](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S4.html)).
Cauchy–Schwarz over four ticks gives

$$
 \gamma^2\langle G_{\hat0\hat0}\rangle
 \ge 3 Q(0,4)^2/16 > 1.101708 .
$$

Here $t$ in the integrals is in periods and $a$ in light-period
lengths. The [Lean file](Budget.lean) checks the finite inequalities
given their stated hypotheses. The metric identities and the physical
identification of these readings are separate assumptions. No source,
Einstein field equation or value of Newton's constant entered this bound.

There are expanding, static and contracting witnesses. For
$\rho=0.995$ choose $a(t)=(1+\epsilon t)/0.630$ in period units with
$\epsilon$ equal to $0.001,0,-0.001$ on this window. All three reproduce
the 5,040 nominal opening bins and the three-trip timing. Equatorial
surface travel with advance 0.630 also gives the bins. The readings
leave the expansion sign undetermined.

## Why an earlier launch matters

The current changes one read before the source loops change. Calling
that moment $t=2$ instead allows $Q(2,4)$ for the late trip. The
two windows overlap. A spatially flat chart with
$1/a(t)=0.82\exp(-0.30t)$ and unit comoving radius then fits the
opening bins and gives a late transit of 1.7701 periods. This
alternative treats the source loop as a delayed read of the current.
It has spacetime curvature despite its flat spatial slices.

There is still an expansion test in the flat spatial case. Write
$f=1/a$ and take the opening trips alone. The mean of $f$ over
the first three periods is at least $2rb/3$. Over the next period
it is below $2r(c_0-b)$. Hence some later scale exceeds some earlier
scale by a factor greater than $b/[3(c_0-b)]\simeq1.76347$. This
statement is conditional on that model class and these local clocks.

## Why empty inertial recession fails even with the earlier launch

In Minkowski coordinates take
$X_n(\tau)=(\sqrt{1+u^2}\,\tau,u\tau n)$ for every station. Its
proper clock is $\tau$. Null separation for stations $A$ apart gives
elapsed proper time $\tau k_A(u)$ for launch at age $\tau$, with

$$
 k_A(u)=\exp(2\operatorname{asinh}(u\sin(A/2)))-1 .
$$

At age $7/16$ and $u=3/2$ this gives **all** nominal opening bins.
Any such shell fitting the two opening trips needs $k_C/k_B>4/3$.
The ratio increases strictly in $u$, since $k_A=2ux\exp(\operatorname{asinh}(ux))$
for $x=\sin(A/2)$. At $u=1$ it falls short. Therefore $u>1$,
$k_S>0.837$ and $k_S/k_C>(s/c_0)^2>0.103$. The ratio bound follows
by dividing $k_A$ by $x^2$ and using monotonicity in $x$. For launch
even as early as time 2 the elapsed time must exceed

$$
   (\tau+2)k_S > 4(0.103)+2(0.837)=2.086
$$

periods. The detector changed within two. This excludes the coasting
inertial shell at that calibration. In the FLRW class identically
zero $G_{\hat0\hat0}$ requires a static flat metric or a unit-slope
expanding or contracting Milne scale. Static and contracting
nonpositive-curvature choices fail on the opening trips by the same
ratio-of-means argument. The hyperbolic ratio is at least the flat one
by concavity of asinh. Thus even with this extra period,
**the component cannot vanish throughout** in the stipulated direct
FLRW class. Accelerated apparatus in flat spacetime, changing response
delays and relay propagation on the measured graph remain distinct
possibilities. No model-independent gravity measurement follows.

## What would turn this into a gravity experiment?

The next independent reading is the source. Hold the travel calibration
fixed, vary the measured transfer and predict a new clock or area
comparison with the same coupling. A sign of curvature cannot supply
the entropy, area and fixed volume identifications of the
[OPH implication](../../crossing/CENTRE.md).
[Jacobson's equilibrium result](https://arxiv.org/abs/1505.04753)
also needs variation at fixed volume. The common clock and emission
calibration above are testable parts of the interpretation.
