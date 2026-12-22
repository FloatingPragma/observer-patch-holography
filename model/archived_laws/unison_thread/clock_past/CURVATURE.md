# The same readings allow opposite tidal accelerations

**2a · 2b.** Put the entire [995-event comparison](README.md) in
one chart centred on 397. Keep every contact comparison, every
incomparability and all 850 central active clock readings. There
are expanding metrics with **opposite signs** for the relative
acceleration of neighbouring freely falling probes. Both obey the
dominant energy condition in the Einstein interpretation. A static
flat chart also works. These are controls on the inference.
None of their stress tensors came from a measured source.

[Exact tests](cones.py) · [Slack](cones.json) · [Trip bound](curvature.json)
· [Curvature calculation](test_curvature.py) · [Return theorem](Return.lean)

## How much can the speed of light in chart coordinates change?

Use time in units of 397's active reference increment. Assume these
intervals measure central proper duration. Use $c=1$. All the
[coordinates](route.json) fit inside the convex cylinder
$-50<t<900$, $|\mathbf x|<60$. Consider

$$
 ds^2=-dt^2+a^2\,d\mathbf x^2,\qquad
 1-1/5000\le a\le 1+1/5000 .
$$

At the slowest allowed speed a straight path still joins every
ordered pair. Even the fastest allowed signal cannot connect an
unordered pair. To check this, use integer time separation $T$ and
squared spatial separation $D$ in common grid units. The
[calculation](cones.py) checks $5000^2 T^2>5001^2 D$ on 485,228
pairs and $5000^2 T^2<4999^2 D$ on 9,287 pairs. No comparison is
null. The bound allows space and time dependent changes of $a$
inside this range. It assumes paths stay in this domain.
A wider band of $1/4000$ already fails this sufficient test.

## A pair of expanding examples

Choose a constant $0<h\le10^{-7}$ and $u=t-53$. Take
$a_1=(1+3hu)^{2/3}$ and $a_2=(1+hu)^2$. The scale bounds above
hold throughout by [integer endpoint tests](cones.py). In these
two homogeneous examples fixed spatial coordinates are free
worldlines. Each observer can take its own position as the origin.
A fixed comoving ball grows in proper volume as $a^3$. Either
example also allows the opposite sign of $h$ on the tested domain.

For clarity the following are **predictions for extra apparatus**,
in time units of the proposed central proper clock. A small freely
falling cloud has separation $L$ along any axis. In these metrics
$H=\dot a/a$ and $\ddot L/L=\ddot a/a$. The orthonormal Einstein
components are $\rho=3H^2$, $p=-2\dot H-3H^2$, in units with
$8\pi G=1$ and no separate cosmological term.

| At 397's tick 53 | First example | Second example |
|---|---:|---:|
| Fractional separation rate | $2h$ | $2h$ |
| Inferred energy density | $12h^2$ | $12h^2$ |
| Pressure | $0$ | $-8h^2$ |
| Relative acceleration per separation | $-2h^2$ | $+2h^2$ |

Both have $|p|\le\rho$. In the first example distances between
these bodies increase while the acceleration is inward. At
$h=10^{-7}$ the difference between the two tidal predictions is
$4\times10^{-14}$ per squared tick. The scale is chosen to exhibit
a degeneracy. It is no estimate for Thread or our universe. Neither
the cloud nor its pressure is a reading here. No claim that the
homes follow those free worldlines is needed or made.

## Why simply rescaling a fixed light cone fails

A different question keeps **every** light cone fixed between
events. Let $g=F^{-2}\eta$ with signature $(-+++)$, smooth $F>0$,
$F(t,0)=1$ and $\nabla_x F(t,0)=0$. This makes 397 a geodesic
whose proper time equals conformal coordinate time continuously.
Assume geometric null convergence $\mathrm{Ric}(N,N)\ge0$. Under
Einstein's equation this follows from the null energy condition.

For a straight null line in the flat coordinates,
$\mathrm{Ric}(N,N)=2\partial_N^2 F/F$. At the axis the temporal
and mixed second derivatives vanish. Thus the spatial Hessian of
$F$ is positive semidefinite there. It is exactly the relative
acceleration matrix for initially comoving free probes at the
axis. **No inward tidal direction is available there.** The two
expanding controls above evade this constraint because their
conformal coordinate intervals and central proper time intervals
differ. Changing a coordinate label alone cannot change a tidal
measurement.

Even matching only the discrete proper intervals limits this
particular chart. Write $f(t)=F(t,0)$, retain the geodesic and
still place its successive closes at consecutive integers of
conformal time. In a unit spatial direction $n$ the relative
acceleration per separation is

$$
 A_n=f F_{nn}+f'^2-f f'' \ \ge\
 f'^2-2 f f''=-4 f^{3/2}(\sqrt f)'' .
$$

The inequality uses $F_{nn}+f''\ge0$ along the axis. These formulas
follow by inserting $g$ in the connection, with the [radial case
checked symbolically](test_curvature.py). If there were an inward
direction at every instant of three successive unit intervals,
$\sqrt f$ would be strictly convex. But $\int_i^{i+1}dt/f=1$
gives one interior point with $f=1$ on each interval, incompatible
with strict convexity. This does not exclude transient attraction.

## A stronger test using the eight transfers

Assume the continuous calibration above over 53–55 and null
convergence on the entire intervening diamond. Every point at
radius $r>0$ in that diamond lies on two straight null segments from
the axis. Follow them outwards from times $t-r$ and $t+r$.
On each segment $F$ starts at one with zero derivative and is
convex. Thus $F\ge1$ and $F_r\pm F_t\ge0$. For any timelike
geodesic, write $v=dr/dt$ and $w$ for squared transverse speed.
The geodesic equation gives

$$
 {d^2r\over dt^2}=(1-v^2-w){F_r+v F_t\over F}+{w\over r}\ge0.
$$

Any positive excursion with radius zero at both ends would be
convex on that excursion, which is impossible.
[The Lean proof](Return.lean) checks the implications from the two
ray conditions and radial equation through the return obstruction.
It takes the geometric identifications as inputs.

The actual vacancy leaves 397, visits 441 at its close 54 and
returns to 397. Six of its eight transfers are incomparable to
397's close 54. Under exact cone agreement those six events are
off the axis **in any such embedding**. A single free geodesic
through the trip is therefore excluded under these assumptions.
The native process exchanges loads at interactions. Neither free
motion nor a continuously ticking particle follows from that fact.

In the particular fitted chart there is an additional
[quantitative bound](curvature.py). Between 397's closes 53 and
55 include all eight transfers and the intervening close at 441.
Each leg's proper duration is at most the straight flat interval
because $F\ge1$. Summing ten square roots rounded **up** to the
grid gives **at most 1.25670** central ticks. A transported hand
measuring two full ticks as proper time would disagree by at
least 0.74330. That value depends on the chosen coordinates.
[The actual first sign on this lineage](../route_hand/README.md#the-return-to-397)
comes at 1013 on 249. It cannot isolate this duration.
[The 512 signs sensitive to write 55](../switch55/README.md) test
a common free turn and do not supply the missing reading either.

## Fixed cones can still have curvature and increasing volume

For example take $F=1+k(t)r^2$, $k=\epsilon(2-t/1000)$ with
$\epsilon=0,10^{-5},2\times10^{-5}$. This keeps all light cones
and the continuous central clock. The areal radius is $r/F$ and
the volume inside a fixed coordinate radius is
$4\pi\int_0^r s^2/(1+ks^2)^3\,ds$. With positive $\epsilon$
both grow. These fixed-radius observers away from the centre
require acceleration. At radius 30 the largest example's
[volume relative to flat](curvature.json) goes from 0.94132 at
100 to 0.96229 at 800.

In the frame $F\partial_\mu$ the [Einstein components](test_curvature.py)
are $\rho=12k+3k'^2r^4$, $p=-8k+4k^2r^2-3k'^2r^4$,
$j_i=4Fk'x_i$. The spatial stress is isotropic. Since $kr^2<0.148$,
$p\le0$ and $\rho-|p|-2|j|=4F(k-2|k'|r)\ge0$. This suffices for
dominant energy by bounding the spatial energy current in any
timelike direction by its temporal component. The central tidal
acceleration per length is **outward** $2k$.

## What could settle this?

A clock on a separately identified free trajectory or a measured
relative acceleration can discriminate some of these choices.
The [OPH spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
also gives a route through a saturated entropy and area bound at
fixed physical volume (`thm:record-stationarity` and
`thm:record-area-response`). That requires a calibrated area,
a common volume and a two-sided preparation family, followed by
the stress and frame hypotheses of the Einstein branch.
The [Lean stationarity result](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
explains what saturation would buy. The count of reports does
not certify physical volume. Neither fitted metric is an
independent survey of area or a record of pressure.
