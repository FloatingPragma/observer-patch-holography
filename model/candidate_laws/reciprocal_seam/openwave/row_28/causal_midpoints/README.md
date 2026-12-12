# What rates fit four free clocks?

Observer 0 and three neighbours have 65 local marks each. Every one of
their **33,670 pair comparisons** is compatible with flat spacetime. On
the same conditional free-clock reading the positive de Sitter rates that
fit are **exactly** $0 < H\Delta < 0.0363963868317163\ldots$, where
$\Delta$ is the common proper duration of one record. The exact endpoint
is the polynomial root below. No angular response, synchronization,
equality of initial velocities, volume per event or packet flight time
enters the upper bound.

This measures how much the four histories can tell us **if** their
comparisons describe the complete causal relation of freely falling
writers. The same hypothesis fails for the wider credited history.
Neither a positive vacuum amplitude nor the relationship of the Level 202
screen to a physical horizon follows. OW-28 stays open.

[Design and extension](DESIGN.md) · [Record replay](measure.py) ·
[Exact inequalities and constructive charts](star.py) ·
[Readings](readings.json) · [Algebra in Lean](Midpoint.lean)

## Which readings the observers compare

Use release `20261203-electric-seams-v1`. The [receipt](readings.json)
includes the release-index and both run manifest hashes. The central
receiver is observer 0 at offset 1597151118. Its first home record sets
zero for that receiver alone. The other writers use their own marks at
offsets 1597151106, 1597151119 and 1597151113. On both mounted Level 202
cuts, replay the journal rule from mutual bookings. Each observer retains
a first copy of an origin's sharp measurement. Each spoke delivers new
facts in both directions at every record from 1 to 64. The three inward
totals are 3,584, 1,505 and 677, and the outward totals are 1,799, 2,702
and 1,767. The leaves have no direct mutual links.

A record is identified by its writer and that writer's count. Every
dependency here advances the count index by one. Along a single writer
all later records follow. Between a leaf and observer 0 a gap of one
or more suffices. Between leaves two or more suffice by going through
observer 0. There is no faster path through any writer. Consequently the
two readings of precedence, credited ancestry and all consultations,
coincide on these four writers. This proof uses reachability. A single
unchanged word need not survive the entire relay.
[Which interventions propagate?](../../row_21/signal_order/JOURNAL.md)

Independently rebuild observer 0's past through 16 and check all credited
paths against the Collider's `order_of`. The 0–8 and 1–15 windows are
direct restrictions of both reconstructed pasts. The 0–64 comparison uses
the [longer beacon readings](../beacon_observation/README.md) and the
spoke proof above. At one pulse per commit, each of the four passive
hands agrees with $(5-\sqrt5)\pi/12$ radians per record. Maximum absolute
phase discrepancy is 0.002525 radians, inside the original simultaneous
99% bound 0.008209 on the stated sampling and unwrap branch. Central
double duty agrees at twice that rate. These are supplied exposures.
The exact elapsed steps below use [declaration c6](../../../CLOCKS.md).
Only the *hypothesis* that each writer traverses one common proper
duration per step identifies the geodesic parameter. The count alone
and the nonzero phase tolerances do not certify that hypothesis.

| Local marks on each clock | Pairs | Ordered | Sharp upper endpoint for $H\Delta$, excluded |
|---|---:|---:|---:|
| 0–8 | 630 | 528 | 0.3338893650 |
| 1–15 | 1,770 | 1,596 | 0.1773238582 |
| 0–64 | 33,670 | 32,896 | 0.03639638683 |

The charts below realize exactly the indicated **four-writer restrictions**.
Extending them to other writers, including every intervening station,
is a separate requirement. The overlapping windows are dependent.

## A test without equal clock gains

In Minkowski spacetime the sum of future causal differences is future
causal, so two causally ordered outer pairs on free clocks imply ordered
proper-time midpoints. This also holds on a causally convex domain of
de Sitter spacetime. Use the unit hyperboloid with signature $(-++++)$.
A free trajectory through $X$ is $X\cosh a+U\sinh a$, with $U$ a unit
future timelike tangent and $a$ the proper interval times $H$. Its
acceleration is normal. In this representation $Y$ follows $X$ exactly
when $Y-X$ is future causal. Indeed, in a rest frame with $X$ the last
coordinate vector, $X\cdot Y>1$ and positive time give the future
hyperbolic geodesic, and equality gives the null line. Conversely
tangent causal vectors are ambient causal and integrate into the
same cone. [Earlier free-clock derivation](../one_way/README.md)

Suppose each clock supplies a symmetric triple with half-spacings $a,b$.
The two outside differences sum to twice $B Y-A X$ for the middle
points and $A=\cosh a$, $B=\cosh b$. Hence
$X\cdot Y\ge(A^2+B^2)/(2AB)\ge1$. In the rest frame of $X$, the time
component of $Y$ is nonnegative. This proves the middle comparison even
for different gains, with no requirement that either outside comparison
be null.

The Level 202 central history contains 1,951 credited events and 5,878
direct links. Of 366,547 arithmetic triple pairs with forward outside
relations, **108 miss the middle**. The earliest failure by last receiving
index uses just six dates. Writer 1597151119 at 0, 1, 2 is compared with
1597151114 at 2, 4, 6 respectively. The first path goes through
1597151117. The last goes through observer 0, 1597151113 and 1597151115.
Observer 0 can verify the full comparison at its ninth record after
home. All four reporters can verify it by their own tenth records.

For all consultations there are 2,002 events in the full past. Keep
the very same 1,951 event labels for testing and allow all paths.
There are **zero** failures among 368,794 eligible windows. A disputed
delivery to 1597151114 at record 3 can actually carry a fresh address
even though the credited history omits it. Thus the exclusion concerns
the conjunction of credited completeness, affine free clocks and
unobstructed vacuum geometry. It does not exclude other signal rules,
accelerated reporters, or a curved region that obstructs paths.
The earlier [stationary test](../comoving_echo/shared_order/README.md)
allowed independent gains but assumed fixed directional travel times.

## Sharp four-clock criterion

Put $h=H\Delta>0$ and reindex each writer's own window from $-T$ to
$T$. This selects a mark on each geodesic without assigning a common
epoch. Write $C_i=\cosh(ih), S_i=\sinh(ih), c=C_1$,
$A=C_T C_{T-1}, E=(c-1)/A, U=(c-1)/c$.

**Claim.** For $T=4,7,32$ existence is equivalent to
$$
U < 3E-\tfrac32 E^2.
$$

**Necessary separation.** Let $Y,Z$ be the two middle points on any two
leaves and $V,W$ their tangent velocities. Comparing mark zero of one
with marks $\pm1$ of the other gives $1-Y\cdot Z>U$ by averaging the
two spacelike comparisons. Comparing marks $(4,2)$ and $(-4,-2)$
gives $1-Y\cdot Z\le(C_2-1)/(C_4 C_2)$ since $V\cdot W\le-1$.
Combining yields $C_4 C_2<2c(c+1)$ and hence $c<9/8$. The difference
$C_4 C_2-2c(c+1)$ has all positive coefficients in $c-9/8$.

**Remaining room near the centre.** Choose an ambient frame in which
the central trajectory is $(S_i,0,C_i)$, with three middle coordinates.
Write each leaf's middle point $Y=(t,r,1-e)$ and tangent $V=(s,p,v)$.
The same-index comparison is spacelike, so $e>0$, and $s\ge1$.
The four ordered spoke comparisons at $(T,T-1)$, $(T-1,T)$ and
their negatives give
$$
|v a-t b|, |v b-t a| \le
(1-e)A-s S_T S_{T-1}-1 \le c-1-e A,
$$
where $a=S_T C_{T-1}, b=C_T S_{T-1}$ and $a-b=S_1>0$.
Eliminating $v$ gives $0<e\le E$ and
$|t|\le\alpha(1-e/E)$ with $\alpha=(c-1)/S_1$.

Project each leaf spatially and subtract the common vector $(0,1-E)$.
For the resulting Euclidean vectors $z=(r,E-e)$, the hyperboloid equation
gives
$$
|z|^2= E^2+2e(1-E)+t^2
\le\max(E^2+\alpha^2, 2E-E^2).
$$
This follows by convexity of the quadratic upper bound on $[0,E]$.
The first term divided by $U$ is at most $U+c/(c+1)\le1/9+9/17<2/3$.
But twice each leaf-pair deficit $1-Y\cdot Z$ is at most the squared
Euclidean distance of the two projections. The three squared distances
sum to $3\sum |z_i|^2-|\sum z_i|^2$. Thus $6U$ is strictly below nine
times the maximum above. This forces the claimed inequality, allowing
all initial velocities and offsets.

**Sufficiency.** Choose $e$ slightly below $E$ such that
$F=3e-3e^2/2>U$. Use zero ambient time at the four middle marks, and
one common time-axis tangent. Keep the centre as above and place each
leaf at last coordinate $1-e$ with transverse radius $\sqrt{2e-e^2}$.
Choose three transverse directions $120^\circ$ apart. Their mutual
deficit is $F$. A cross inner product at records $i,j$ is
$C_{i-j}-D C_i C_j$, with $D=e$ on spokes and $F$ between leaves.
Same-index pairs are spacelike. Adjacent spoke pairs are ordered since
$e A<c-1$. Adjacent leaf pairs are spacelike since $F c>c-1$.
All larger lags follow by transitivity through the centre or waiting.
The flat chart uses stationary leaves of radius 0.65 light steps on the
same three bearings. A flat leaf separation $0.65\sqrt3$ is between
one and two steps.

**Endpoint.** Put $x=c-1$ and $2A=C_{2T-1}+c$. The polynomial
$2A^2-6cA+3cx$ must be negative. For each listed window its constant
and linear coefficients are negative and all higher coefficients are
positive. Thus there is exactly one positive root. The replay isolates
it with rational endpoints separated by $10^{-18}$ in $x$ and verifies
a strictly separated chart at the lower endpoint with exact arithmetic.
The [tests](test_midpoints.py) also use the original hyperbolic functions
and off-boundary controls. At $h=0.05$ the short windows allow a chart
and the 65-mark histories exclude every one. [Lean](Midpoint.lean)
checks the scalar midpoint, elimination, projection sum and count-error
inequalities. The geometric derivation and branch assumptions are
explicit above.

## What would determine the missing rate?

On the stipulated de Sitter branch **one independently normalized
four-volume** between two marks on a free clock suffices. Use $c_{light}=1$.
The [proper diamond volume](../volume_readout/README.md) for duration $s$
is
$$
V(s)=4\pi\int_0^{s/2}(s-2r)r^2 f(Hr)\,dr,\qquad
f(y)=\mathrm{sech}^2 y\,(\tanh y/y)^2.
$$
This is the geometric volume integral, with $f(0)=1$. Both factors
decrease strictly for positive argument, the second by strict concavity
of $\tanh$. Consequently the ratio to the flat value $\pi s^4/24$
decreases strictly with $Hs$. The inference requires proper duration
and volume in linked units. The integral assumes no measured optical grid.

Test one proposed calibration on **the same histories**. From observer
0's first post-home mark to its fifth and ninth, respectively, the two
orders both give 17 and 76 strictly interior records. Any admitted
$h<1/25$ forces $V(8\Delta)/V(4\Delta)>15.49705$. In fact, after
rescaling the integration variable, the ratio is 16 times a weighted
average of $f(2y)/f(y)=(1-u)/(1+u)^4$, with
$u=\tanh^2 y < (2/25)^2$. The measured count ratio is $76/17$.
Even a common positive gain with relative errors bounded by $\delta$
around each gain times proper volume requires $\delta>0.55221$.
This excludes the deterministic constant-gain count reader on this
branch. It says nothing about a stochastic sampling rule with its own
uncertainty or a different calibrated density.

The [causal precursor](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L343)
constructs an order. The [count-clock proof](../../../../../../paper/tex_fragments/SOURCE_COUNT_CLOCK.tex)
needs its volume hypothesis. The [Einstein implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L35)
takes a vacuum reference, common entropy and tomography source, coupling,
null balance, Ward and Bianchi identities and connectivity. Adding a
constant multiple of the metric to the stress leaves all null contractions
and its divergence unchanged. Absolute stress normalization or a geometric
reading is essential. Even vacuum Einstein dynamics requires control
of the Weyl curvature to use this constant-curvature model. On that
branch a positive measured $H$ would give the late acceleration
$D''/D=H^2$ and $\Lambda=3H^2/c_{light}^2$. The four histories admit
both zero and the conditional screen value. They have not selected a
late freely falling receiver, zero stress, a proper volume standard or
a reception horizon. The [same-horizon hypothesis](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L32)
remains a separate requirement for the fixed screen amplitude.

## Replay

From the research repository root with the Collider checkout alongside it,
use the first command for the deposited records. The archive option also
compares the bounded material and spoke readings on both mounted cuts.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.causal_midpoints
python3 -B -m "$m.measure"
python3 -B -m "$m.measure" --archive '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m unittest "$m.test_midpoints"
cd Lean
lake env lean -j 1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/causal_midpoints/Midpoint.lean
~~~
