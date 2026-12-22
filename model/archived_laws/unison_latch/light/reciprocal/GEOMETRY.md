# How far could the two hands have travelled?

**2a · Clock input.** The [controlled comparison](README.md) concerns
the same L1 opening 202612922 as [the ordinary loop forecast](../windows/SINGLE.md).
On their first active write 24 and 62 meet first, exchange hands and
each make two more comparisons without another exchange. The
[ordinary delivery](../windows/held.json.gz) fixes those facts.
The threshold comparison uses controlled replicas. The two ordinary
signs alone do not fix the phases to this precision.

**2b · Conditional conclusion.** At the proposed spatial scale, neither
the growing chart nor its stationary rival can carry these phases as
proper clocks travelling between the designated homes. A smaller scale
survives the finite tolerance. A free turn before transfer, with the
channel carrying the resulting phase, need not time the trip at all.

## What is being timed

Supply one common proper period $T=\pi/(6\ln 3)$, unit limiting speed,
fixed comoving homes, unit lapse and zero shift. Take the origin of
each home's first period separately. The two hands leave their source
homes at the respective starts and are read at the destination homes
by their ends. The available durations in units of $T$ are
$1+\delta,1-\delta$. The shorter interval $I$ has length
$L=1-|\delta|$ and lies inside **both** stations' full periods.
These are assumptions about event locations and timing, independent
of the clock used to deliver the records.

For this shorter journey, let $t$ be total proper duration in periods
and $p$ the proper duration before the first port operation.
Then $0\le p\le t\le L\le1$. The [placement test](PLAN.md) prices
$1-p=(1-t)+(t-p)$, including time spent after the first operation.
On its calibrated branch the slope and padded threshold imply

$$
1-p\le(2\cdot2^{-22}+2\cdot10^{-9})/0.07 < 10^{-5}=\epsilon .
$$

Thus even the offset obeys $|\delta|\le\epsilon$ under this model.
[Clock.lean](Clock.lean) checks scalar implications with the response
and travel inequalities as inputs.

## Endpoints only

Use the [scheduled positions](../windows/SCHEDULE.md). Normalize the
sum of the three unit corner vectors of each home. For faces
$(5,34,30)$ and $(5,30,33)$ the resulting angle is
$\theta=0.35495878645$ radians. Put $\rho=0.995$, $A=a/T=b/6$ and
$z=2\rho\sin(\theta/2)$. Distances are in units of $a$. The flat
model has radius $\rho a$. Its loop response always uses the surface
even if the travelling clock can cross through the interior.

| Clock path | Distance $D$ | Minimum fractional loss at $b=1$ | Static upper bound on $A$ | Static upper bound on $A$ with first meeting fixed |
| --- | ---: | ---: | ---: | ---: |
| Curved interior, $2\arcsin(z/2)$ | 0.353165264 | 0.00173380 | 0.01266299 | 0.000055976 |
| Euclidean chord, $z$ | 0.351332757 | 0.00171584 | 0.01272903 | 0.000056050 |
| Surface arc, $\rho\theta$ | 0.353183993 | 0.00173398 | 0.01266231 | 0.000055975 |

For constant scale, integrate the unit vector
$(\sqrt{1-\beta^2},\beta)$ along the path, with $\beta$ the local speed.
Its integrated norm is at most $L$. Hence $t^2+(AD)^2\le1$ and
$AD\le\sqrt{\epsilon(2-\epsilon)}$. The endpoint bound alone is sharp
with aligned origins and constant-speed shortest paths. Even taking
$b=0.998$ throughout exceeds the permitted distance. Keeping the
loop travel allowance $0.630$ per period requires a local loop speed
$0.630A$, at most $0.007978$ for the curved endpoint model.
The [two-window comparisons](../windows/BOUNDS.md) concern other
preparations and sampling events. Their propagation speed cannot be
assigned to these hands from those readings.

## A localized first operation changes the order of the bound

Place the first port operation and link at the common midpoint of
side 27, the normalized sum at corners 5 and 30. Its distance $h$
to either home is 0.178649450 in the curved chart. This differs
from $D/2$. The first operation must occur at least $1-\epsilon$
periods after departure. Even at causal speed, only $\epsilon$
periods remain to cover the distance to the receiving home.

For a static scale, include the outward flight too. If the remaining
path has length at least $k$, then

$$
\sqrt{(1-\epsilon)^2+(Ah)^2}+Ak\le1 .
$$

With $k=h$ this is exactly $A\le\epsilon(1-\epsilon/2)/h$.
The bound is sharp for just this meeting. Equal offsets, opposite
outward flights at constant speed and causal returns attain it,
as a limit for timelike returns. If the transported clocks must
also visit both later midpoints in order, the shorter of the two
remaining curved routes has $k=0.748668051$ rounded. The same
inequality gives $A<0.000013358$. Those extra waypoints concern a
physical carrier. The service order alone constrains information.

## Arbitrary positive scale

Use period coordinate $s=\tau/T$, $r(s)=T/a(\tau)$ and either
station's full period $W$. Extend $\beta$ by zero from $I$ to $W$.
Write $J=\int_W r^2 ds$, $Q=\int_W r\,ds$ and $M=\sup_W r$.
Cauchy–Schwarz gives

$$
D^2\le J\int_I\beta^2 ds
\le J(L-t^2/L)\le J\epsilon(2-\epsilon).
$$

Thus the curved case needs $\sqrt J\ge78.97035$. With a fixed first
site the final leg further requires $M\ge h/\epsilon>17864$.
Before the operation $\int\beta^2/2$ is at most elapsed time minus
proper time. Afterwards $\int\beta^2$ is at most elapsed time.
Their sum is at most $L-p\le\epsilon$. Applying Cauchy–Schwarz to
$\beta/\sqrt2$ before and $\beta$ after yields
$(h/\sqrt2+k)^2\le J\epsilon$. In the [closed FLRW chart](../windows/BOUNDS.md)
alone $T^2\langle G(n,n)\rangle\ge3J$ for comoving $n$. This
necessary geometric component exceeds 18,708 from endpoints or
27,902 with $k=h$. No stress measurement or gravity law follows.

A bound on $Q$ needs extra input. Weight the same unit vector by
$r$ on $W$. Its first component integrates to at least $Q-M\epsilon$
and its second to at least $D$. Hence $M\epsilon\ge Q-\sqrt{Q^2-D^2}$.
Keeping the proposed loop speed 0.105 and allowance 0.630 fixes
$Q=6$, requiring $M>1040$ even without locating the first operation.
Allowing $Q\le6/0.998$ still requires $M>1038$.

## What survives and what the exact limit would exclude

For a **finite-tolerance timing example**, take $A=10^{-13}$ and
loop speed $6.3\times10^{-14}$ with aligned home periods. All 5,040
delay bins agree for both loop geometries. Wait at home until the
last $10^{-8}$ of the period. Divide that tail into 121 equal slots,
one per ordered meeting plus return. Move to each assigned site
before its slot ends and exchange there. Every surface leg is below
0.325, so even using just one slot per leg requires speed below
0.0004. The two hands each accumulate at least $1-10^{-8}$ before
the first operation. This exemplifies the conservative timing
inequalities only. It predicts neither the exact probabilities nor
how the appointments, processing and readings are generated.

If both probabilities **exactly** equal the full-turn predictions on
the certified branch, then $p=t=L=1$ on the shorter path. Therefore
$\beta=0$ almost everywhere. An absolutely continuous causal path
cannot connect distinct fixed homes for any finite positive scale,
even one varying arbitrarily in time. This conclusion needs exact
equality. Finite brackets admit shrinking the scale. Moving stations,
a spatially varying lapse, coincident contact regions or a clock
whose phase advances separately from transport change the inference.

[Calculation](geometry.py) · [Tests](test_geometry.py)

~~~sh
python -B -m model.candidate_laws.unison_latch.light.reciprocal.geometry
python -B -m pytest -q model/candidate_laws/unison_latch/light/reciprocal/test_geometry.py
~~~
