# Could different positions within the patches erase the difference?

Keep the [ball, duration and clock hypotheses](BALL.md) but
let each station choose any **fixed** direction in its closed
spherical triangle. With one common division of the two periods
between outward and return legs, $R<0.004785$. With equal near
legs and arbitrary far division, $R<0.004790$. The [loop test](LOOP.md)
instead allows independent clock offsets at fixed face centres.

[Plan](SECOND_ANGLE_PLAN.md) · [Measurements](side.npz) ·
[Reader](clock.py) · [Bounds](clock.json)

## 2a · Which comparison?

Subtract the measured triplet angles for each neighbour and the
opposite trip directly, keeping both reflected phases. The
three-period search covers all possible duration differences
in the ball. For either neighbour, near minus far is at most
0.000006869 periods. Use half this upper bound, denoted by $e_0$,
for a bound per leg. This direct comparison is a refinement of
the original comparison to waiting, which gives $R<0.006766$ on
unit legs using twice the largest absolute uncertainty.

## 2b · There must be an angular gap

The [measured Gram matrix](../watch/PATCH.md) represents each
station direction as a normalized convex combination of its three
corner vectors. Put $c_*=1/\sqrt5$. Home 1 shares a side with
each of 0 and 5. They omit different corners of 1. At least one
omitted weight is at most one half. For that neighbour the omitted
row has entries at least $-c_*$, and the two remaining rows have
entries at least $c_*$. The unnormalized dot product is nonnegative.
Every entry across 1 and 12 is at most $-c_*$, so normalization
only makes that upper bound more negative.

Allow entry error $\eta=10^{-12}$ and let
$h=(1+2c_*)/3-\eta$ bound the squared norms below. The resulting
gap of central cosines is at least
$g=c_*-\eta(1+1/h)>0.44721359549$. The chosen neighbour has
cosine at least $-10^{-10}$. These bounds require one location for
home 1 across preparations. The reader checks all relevant blocks.

### A common time split, including unequal legs

Write $M(T,\theta)$ for maximum duration at fixed $k$. A maximizing
path satisfies $\ddot x=Q(t)x$, $0\le Q\le8$. For the scalar
solution $D''=QD$, $D(0)=0$, $D'(0)=1$, comparison of the integral
equations gives $t\le D(t)\le B(t)=\sinh(\sqrt8\,t)/\sqrt8$.
In the plane containing the endpoints write $x(T)$ as a multiple
of $x(0)$ plus $D(T)v(0)$. Angular momentum conservation gives
$x(T)\wedge v(T)=R^2\sin\theta/D(T)$.

Compare paths with common start, fixed time $T$ and final angles
$\theta,\theta+d$. Joint concavity from [the leg proof](BALL.md)
bounds the difference of the integrals by the first variation at
the first path. The interior terms cancel by the geodesic equation.
The endpoint momentum is $-Ev(T)$, with $E\ge1$. Thus for $d>0$

$$
 M(T,\theta+d)-M(T,\theta)
 \le -E R^2\sin\theta\,d/D(T)+ E R d^2/2.
$$

At timelike far separation the energies are uniformly bounded by
$(1+4R^2)^2 T/\sqrt{T^2-d_f^2}$ using the far chord length $d_f$,
the straight trial and $M=\int N^2/E\,dt$. Sum over a partition
and let its mesh vanish. The quadratic errors disappear. A null
far endpoint follows by continuity. Hence the nearer maximizing
leg exceeds any far one of the same wall duration by at least
$R^2g/B(T)$. The reciprocal of $B$ is convex, so even with a common
unknown split into $T,2-T$ the round-trip gap is at least
$2R^2g/B(1)$. This gives the first bound.

### Relax only the far turnaround

Use the [quadratic comparison](LOOP.md) at the actual $k$, with
the straight limit $f_c(T)=(1-c)/T$ at zero. Convexity for the
opposite pair again permits any division of two wall periods.
Use the unit quadratic trial on the chosen nearer pair. Its mean
quadratic cost divided by $u=R^2$ is $f=f_c(1)\le3$, since
$\lambda\coth\lambda$ increases to less than 2.85 for
$\lambda\le\sqrt8$. The conserved quantity
$J=(|v|^2-\lambda^2 r^2)/(2u)\le1.0001$ even at the allowed
negative cosine. Hence $\int|v|^2=(f+J)u$ and
$|v|^2\le10.0002u$.

The integral of the first remainder $(N-1)e$ in the quadratic
comparison is at most $[kf-(f^2-Jf)/2]u^2$ because
$2kr^2=e-Ju$ and $\int e^2\ge(\int e)^2$. This is at most
$9.00015u^2$. The other remainder integrates to at most

$$
 \frac{1.04\cdot10.0002\cdot4.0001}{2(1+\sqrt{1-0.100002})^2}u^2 .
$$

The sum is below $14.5u^2$. The difference of the unit quadratic
costs is at least $ug/B(1)$ by the explicit formula for $f_c$.
Therefore $u[g/B(1)-14.5u]\le e_0$. At $u=0.01$ the left
side exceeds the measurement bound. Concavity leaves only the
branch below the smaller root, giving the second bound. Both
inequalities keep all signs and windings allowed by the measured
probability intervals. Neither proves the clock measures proper
time on these prescribed routes.
