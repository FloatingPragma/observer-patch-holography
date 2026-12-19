# A finite transverse test and the remaining calibration

**2a · 2b.** The [measurements](README.md) are signed load
passages. The interpretation below lends them a stationary
spacetime, angular positions and a causal speed bound. None of
those inputs is inferred by naming an appointment a light ray.

## From actual transfers to an angular cost

Use light speed one. Suppose a central observer has established
static spherical radar coordinates, central proper time $t$ and
radial coordinate $r$. Write

$$
 ds^2=\gamma(r)^2[-dt^2+dr^2+B(r)^2d\omega^2].
$$

Assume $\gamma>0$, a regular centre and a common shell $r=R$
for the stations being tested. Their proper rate is $\gamma(R)$
against central time. Their areal radius is $w=\gamma(R)B(R)$.
They all use the same proper unit, one active write. The shell
rate can be unknown. An angular separation $\theta\in[0,\pi]$
means the angle between their unit directions.

A causal trip pays at least the optical length in central time.
If $|B'|\le1$ on the domain of all competing paths, the map to
the Euclidean point $B(r)\mathbf n$, with direction $\mathbf n$,
does not increase optical length. Indeed,

$$
 |d(B\mathbf n)|^2=B'^2dr^2+B^2d\omega^2
 \le dr^2+B^2d\omega^2 .
$$

Thus in shell proper units the shortest trip has duration at
least $2w\sin(\theta/2)$. The bound is attained in the flat
metric. For $|B'|\le L$ divide this lower bound by $\max(1,L)$.
For motion confined to the shell the stronger lower bound is
$w\theta$. If signals may follow any null path, the fixed-radius
arc is also an **upper** bound on the earliest causal travel
time. This upper bound needs accessibility of the whole arc.
An arbitrary delayed message has no such upper bound.

The optical bound assumes no unaccounted bypass. For a path
reported at several stations, use each stop as a spacetime visit
only if the physical interpretation requires it. An alternative
is to use only the endpoints. A closed path then has zero net
displacement. Paired contact words by themselves neither resolve
the intervening times nor establish that one physical carrier
traverses the path.

## Eliminate clock origins

For an observed path $e$ from $i$ at close $t$ to $j$ at close
$t+1$, write $c_e$ for the sum of relevant lower angular costs.
In shell proper units with arbitrary time origins $b_i$,

$$
 w c_e\le 1+b_j-b_i .
$$

For a directed cycle $P$ of $k$ paths this yields
$w\sum_P c_e\le k$ by [offset_free](Travel.lean).
No synchronization is used. The strongest such upper limit is
the reciprocal of the maximum cycle mean. It is sharp for **these
inequalities**. At that value every cycle of edge increments
$wc_e-1$ has nonpositive sum. Taking the maximum path weight into
each vertex from a new zero-cost source gives finite offsets that
satisfy every edge. This feasibility result does not fit the
intermediate slots or produce a spacetime. A graph without a
positive-cost cycle gives no upper bound of this kind.

For errors of at most $\delta$ per local increment allow the
offset to drift by at most $\delta$ at each step. At the junction
of two paths, only the clock readings at labels $t_{j-1}+1$ and
$t_j$ enter. Replace $k$ by $k+\delta D_P$ for an upper budget
or $k-\delta D_P$ for a lower budget, where

$$
 D_P=\sum_{j=1}^k |t_{j-1}+1-t_j|
$$

with cyclic indices. These inequalities require the calibration
also in the intervening gaps. They do not require constant errors.
An error $\alpha$ per angle changes either a chord or an arc by
at most $\alpha$. Subtract $n_P\alpha$ from the summed lower
cost and add it to the upper cost for $n_P$ angles. A nonpositive
denominator supplies no cap. The error comparison evaluates the
original witnesses with these allowances and makes no claim of
optimality after errors.

## How to obtain a lower endpoint

Let $U$ be the preceding upper limit. On any other cycle $Q$
with $m$ paths, let $d_e$ sum the angular arcs through the stops.
Assuming access to the arcs, the total excess over shortest
travel is at least

$$
 m-\delta D_Q-U\left(\sum_Q d_e+n_Q\alpha\right).
$$

Divide by $m$ to bound at least one reading from below.
[The reader](read.py) uses the larger of zero, the bound on a
minimum mean arc cycle and a drift control on a contiguous
two-write out-and-back with smallest arc sum. The latter choice
is retrospective. This excess can be waiting, subluminal motion,
a detour or a failure of the hypothesized station clock or
angular calibration. The selected signs of load supply no promise
of a fastest flight.

Conversely, independent calibration could bound excess. Suppose
total time on $Q$ is at most $w(\sum_Q d_e+n_Q\alpha)/v+E$
with $v>0$ and a validated allowance $E$ for the whole cycle.
For instance a guided shortest arc, speed at least $v$ in light
units and bounded total waiting would suffice. Then

$$
 w\ge \max\left(0,
 \frac{v(m-\delta D_Q-E)}{\sum_Q d_e+n_Q\alpha}\right).
$$

[two_sided](Travel.lean) checks the algebra of these endpoints.
The two returns at 507 exclude small $E$ at $v=1$ on their
short route. For the isolated double on L3-1573002 the first
circuit has six links and one clock increment, so
$U=(1+\delta)/(0.546141-6\alpha)$. The second trip has two
links and two increments, giving
$E\ge2-2\delta-U(0.184144+2\alpha)$ for that light-speed claim.

## Relation to fixed volume and gravity

An independently timed guided pulse would distinguish the
[central-count rivals](../nested_volume/RIM.md). At their common
radar radius $R$, their predicted durations for angular arc
$\theta$ on a station clock are $R\theta$ and
$R(1+4\epsilon)\theta$. For example $|\epsilon|=1/5000$
requires distinguishing a relative change of 0.0008. With
equal relative error bounds $\eta$ on both predictions,
separation by disjoint intervals requires
$\eta<|4\epsilon|/(2+4\epsilon)$. The present load passages
lack an independent flight-time or waiting calibration at
anything like that precision.

If interval bounds for $w$ were available on concentric shells,
then $A=4\pi w^2$ is independent of any chosen transverse
calibration from central counts. A calibrated radar clock profile
$\gamma(r)$ would give
$V_3(R)=\int_0^R A(r)\gamma(r)\,dr$.
Alternatively if the [independent mixed count density](../nested_volume/RIM.md)
$J=\rho\gamma^2 A/2$ were established, use
$V_3'(r)=\sqrt{2J A/\rho}$. Enclose the integrand on each
shell including angular and radial variation and invert both
volume bounds to compare at common proper volume. A single
rim has no such inversion. Assuming equal radar radii would
not supply equal volumes.

For connection to the [same-source comparison](../compass/LATE.md),
suppose the specified low and high preparations have identified
those very rims and volumes, and the total source, first-law
and entropy-balance hypotheses imply
$kL-e\le\eta(A_{\rm low}-A_{\rm high})$ with $\eta>0$.
Then a radius cap $U$ on the low preparation necessarily gives

$$
 kL-e\le4\pi\eta U^2 .
$$

[contrast_cap](Travel.lean) proves this implication. With two
positive endpoints in each preparation one could compare the
entire interval for the area difference against the independently
predicted one. The [paper's fixed-volume lemma](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
also needs a geodesic-ball identification, the matching reference
and an expansion error before inferring a curvature component.
The actual readings establish none of the volume matching, total
source or stationarity assumptions. A larger upper limit in the
high group cannot be used as evidence for a larger rim.

## How the numerical certificates work

[Two independent frame calculations](paths.py) use the recorded
neighbour lists and the shared sides of recorded triangles. The
row directions of the first three eigenmodes are normalized.
The chord norm in one frame and the dot and cross angle in
the other agree under the chord formula within $10^{-10}$.
The declared lower chord cost is the floor in millionths minus
one. The upper angular arc cost is the ceiling in millionths plus
one and the lower arc cost is three units less. Equal endpoints
have zero chord cost. Agreement of two implementations is a
numerical check. The physical interpretation of those intervals
and the 0.001 rad sensitivity allowance are assumptions.

[Karp's maximum cycle calculation](cycles.py) only proposes an
extremum. For integer weights $a_e$ and candidate mean $p/q$,
the code constructs integer potentials $y$ and checks every edge
$qa_e-p\le y_j-y_i$. A closed equality cycle certifies the
opposite inequality for the maximum. Apply this to negative weights
for minima. Acyclic cases are checked by sink removal. Each witness
in [results.json](results.json) gives its integer sum, number
of paths, drift span, number of angles and list of launch labels,
signs of load and traversed homes. All reported upper endpoints
round up and lower endpoints round down to six decimals.
