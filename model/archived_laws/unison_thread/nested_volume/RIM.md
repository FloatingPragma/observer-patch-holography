# What would a count calibration buy the observer?

**2a · 2b.** A central observer could combine a calibrated four-volume
count with an independent off-centre clock rate to measure a rim.
Even perfect counts in every central diamond and one matched proper
volume leave different rim areas possible. This is a conditional
calculation for the [nested count test](README.md). The tested
Thread orders lack the required bulk calibration.

## An inversion with two readings

Assume physical light emission and return labels $u,v$ on the
central proper clock. Put $t=(u+v)/2$, $r=(v-u)/2$ in units with
light speed one. Assume spherical symmetry, a regular radial domain
without ambiguous returns, complete angular coverage and metric

$$
 ds^2=-C(u,v)\,du\,dv+w(u,v)^2d\omega^2,\qquad A=4\pi w^2,\quad C>0 .
$$

Suppose separately identified events have calibrated constant density
$\rho>0$ per proper four-volume, or carry validated weights with that
normalization. For a central diamond count $D(a,b)$ the events have
$u\ge a,v\le b$. Integration of the volume element over angles gives

$$
 J(u,v)=-\partial_a\partial_b D(u,v)=\frac{\rho C A}{2}.
$$

An independent clock staying at fixed $r$ and direction has
$d\tau/dt=\sqrt C$. This, with $J$, gives the
[conditional area](Rim.lean) and proper slice volume

$$
 A=\frac{2J}{\rho C},\qquad V_3(t,R)=\int_0^R A(t,r)\sqrt{C(t,r)}\,dr .
$$

Match the volume by inverting the monotone integral in each preparation.
Alternatively an independently measured full profile
$P=\partial_R V_3=A\sqrt C$ gives $A=\rho P^2/(2J)$ and
$\sqrt C=2J/(\rho P)$ away from the centre. Differencing that same
volume to define the area already assumes a calibrated radial thickness.

For a finite rectangle $B$ away from $r=0$, let $n$ be its count,
$e$ an absolute error bound in count units, and let $m,M$ bound
$\rho C$ throughout with $0<m\le M$. Its mean area with respect to
$du\,dv$ lies between

$$
 \frac{2(n-e)_+}{M|B|}\quad\text{and}\quad
 \frac{2(n+e)}{m|B|}.
$$

Four cumulative count errors add in this bound unless a tighter joint
bound is justified. Inferring a specific rim requires control of variation
within the cell. For instance an area oscillation bound $\delta$ adds
$\delta$ on either side, with the lower endpoint clipped at zero.
With bounds on $C$ and $A$ across contiguous radial shells, integrate
the lower and upper products $A\sqrt C$ separately and invert in reverse
order to enclose the matched radii. The inner unresolved volume and
time interpolation also need bounds.

A more restrictive assumption changes what can be inferred. For a
conformal rescaling of flat radar coordinates, $w=r\sqrt C$.
Then $A=r\sqrt{8\pi J/\rho}$ follows for $r>0$. This extra relation
selects the transverse response. The records have to test it independently.

## Two static metrics with the very same central counts

Begin with flat space. With $s=r/R$ take a smooth cutoff $\chi$ equal
to one through $s=1$, zero from 2 outwards, and valued in $[0,1]$. Set

$$
 F=1+\epsilon(5s^2-28s^4+27s^6)\chi(s),\qquad
 g_F=F^{-2}(-dt^2+dr^2)+F^2r^2d\omega^2 .
$$

Take $0<|\epsilon|\le1/5000$. The polynomial is bounded in magnitude
by $2196$ on the support. The origin is regular, $F(0)=1$, $F'(0)=0$
and the centre is geodesic. Every radial ray gives $t\pm r$ labels.
Angular motion cannot lead to an earlier arrival since causal curves
obey $|dr/dt|\le1$. The angular area scales by $F^2$ and the radial
two-volume by $F^{-2}$. Hence **the entire proper four-volume element,
both central bounds of every event and all central diamond volumes
agree exactly**. This even allows the very same points counted under a
fixed density. Their noncentral pairwise order can differ.

The slice measure, after angular integration, is $4\pi r^2 F\,dr$.
Since $5/5-28/7+27/9=0$, the volume through $R$ is precisely
$4\pi R^3/3$ in both descriptions. The relative rim area is
$(1+4\epsilon)^2$, whereas a clock fixed there records the relative
rate $1/(1+4\epsilon)$. Repeating the central count cannot decide
between the two. Comparing a clock held at that matched radar radius
to the centre, or measuring transverse propagation independently, can.

The change reaches the centre. Put $c=5\epsilon/R^2$. Proper radial
length is $l=r-cr^3/3+O(r^5)$ and the warping radius is
$w=Fr=l+4cl^3/3+O(l^5)$. The spatial scalar curvature
$-4w''/w+2(1-w'^2)/w^2$ at the origin is $-48c$.
The slice is static with vanishing extrinsic curvature, so the
central normal component $G_{uu}$ is $-24c$, where $u$ here denotes
the observer velocity. Applying a small-ball expansion to a family
whose variation scale is itself $R$ would require uniform remainder
bounds. The rim comparison above uses exact volumes instead.

Even a finite list of matched positive radii can be kept. Choose
$F=1+\epsilon f$ with a smooth bump at the target radius and for each
interval between successive cuts, starting with zero, add a smooth
bump strictly inside that interval. Give the latter the negative of
the initial $r^2dr$ moment on that interval divided by its own
positive moment. This cancels every interval integral without changing
$f$ at the cuts. Take small enough $\epsilon$ for positivity.
This variant changes the target area and can leave the centre flat.

Unlike the [conformal example](../optical_order/AREA.md), this family
preserves all central four-volume counts. It makes no invariance claim
for nonradial propagation, exterior electromagnetic experiments or
other observers' full diamonds. It does not challenge the
[spacetime theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
*One order and one clock through every event leave one metric*.
That theorem uses full chronological comparisons and proper clocks
through all events in a common smooth strongly causal spacetime.

## Connection to the gravity test

The paper's *Area at fixed volume* requires a local geodesic ball
with zero extrinsic curvature at its centre and a matched reference.
A time-dependent radar slice must meet that condition or supply its
correction. [radius_contrast](../../../../Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean)
uses matched proper-volume increments, two positive effective
shell areas, the independent radial chart error and a balance residual
$s_i+\eta(b_i-a_i)=e_i$. The [electrical comparison](../compass/LATE.md)
concerns one proposed contribution to a source integral. It supplies
neither those increments nor a measured balance residual.

A decisive next comparison would identify an actual repeatable signal,
measure the rate of an independently tracked clock at fixed return
range and measure a transverse response to the same source there.
Compare the product of clock rate squared and rim area to a separately
calibrated count prediction. Keep a surface-only explanation in the
comparison. The present contact opportunities cannot supply all three.
