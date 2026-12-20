# Moving stations can reproduce the L1 timing bins in flat spacetime

**2a · Recorded times.** On Latch opening 202612904, reversing the
offers at contact 69 on write three changes loop 12 at time 4 and
loop 17 at time 5. Receiver 8 can read 12 on its own face and check
17 in the delivered journal. The [two later windows on 202612905](FURTHER.md)
add a more stringent comparison. We ask whether direct light travel
in Minkowski space can give all these times on one schedule of clocks.

**2b · Interpretation.** Yes, if the stations can accelerate and light
can cross their moving surface. One explicit trajectory works for
emission at the first changed source loop. A second works for emission
at the earlier gain with a delayed local source register. Each uses
one motion for every station on every opening. Both examples have
**zero spacetime curvature**. They leave intact the [conditional bound
for comoving FLRW stations](../refinement/BUDGET.md). The extra freedom
here is the motion of the apparatus.

[Calculation](moving.py) · [Results](moving.json) ·
[Independent ray checks](test_moving.py) · [Earlier records](further.json) ·
[Additional preparations](PLAN.md)

## From one clock reading to the next

Put $c=1$ and use one active period, conditionally $\pi/(6\ln 3)$
in modular units, as one unit of proper time on every station.
The first loop sample is time zero. Keep the [same angular frame](../refinement/chart.py).
For unit direction $n$ place the station at Minkowski coordinates
$(T(t),R(t)n)$ on its proper clock $t$. At integers $j=0,\ldots,8$
use the table in [the reader](moving.py), including its common factor
of three. These are fitted coordinates. The time origin of $T$ is arbitrary.

To realize each step let $D=\sqrt{\Delta T^2-\Delta R^2}$,
$\eta=\operatorname{atanh}(\Delta R/\Delta T)$ and
$\xi=\operatorname{acosh}D$. The smallest $D$ exceeds 1.19.
Use radial rapidity $\eta+\xi$ for the first half tick and
$\eta-\xi$ for the second. At rapidity $u$, the rates of change of
$T,R$ are $\cosh u,\sinh u$. The integrated increments are exactly
$D(\cosh\eta,\sinh\eta)=(\Delta T,\Delta R)$. Thus each tick has
unit proper duration and each station is timelike. The turns are
supplied impulsive accelerations. The largest speeds are about
$0.981c$ and $0.99996c$ for the gain and loop examples respectively.

For emission at $i$, light has reached a station of separation
$\theta$ by $j\ge i$ precisely when

$$
 \sin^2(\theta/2)\le
 \frac{(T_j-T_i)^2-(R_j-R_i)^2}{4R_iR_j}.
$$

This is the Minkowski interval between the two events. A timelike
receiver crosses the future light cone at most once. Use the nearer
source endpoint, and take the first integer satisfying the inequality.
The receiver registers the first arrival by that sample. This assumes
visibility and no additional response delay at the destination.

Both examples launch the opening shifts at zero. For a swap on write
$w=2,3$ the loop example emits at $w$. The gain example emits at $w-1$.
In that example the two source endpoints report locally at $w$,
one period after emission. There are 122 such readings in the isolated
sample. A requirement of prompt registration at the emitter itself
would discard this version of the gain example.

## What the records test

For each of the three launch settings both geometries give every one
of the 5,040 **nominal** source-to-loop bins and 14,280 off-site
source-to-contact bins. At a contact take the earlier of its two loop
times. The incidence prediction for a loop is $w$ plus the minimum
number of primal edges from a source endpoint, with $w=0$ at the
opening. Add one to convert a loop time to a journal write.
These counts enumerate the layout. The actual timing comparisons
below cover the measured subset of loops.

| Opening | Source | Write | Receiver loop | Measured first time | Gain example | Loop example |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 202612904 | 69 | 3 | 12 | 4 | 4 | 4 |
| 202612904 | 69 | 3 | 17 | 5 | 5 | 5 |
| 202612905 | 75 | 2 | 16 | 4 | 4 | 4 |
| 202612905 | 75 | 2 | 2 | 7 | 7 | 7 |
| 202612905 | 68 | 3 | 23 and 25 | 6 | 6 | 6 |

Compare each altered delivery with its own control. Use the first
time the maximum absolute difference among four loop channels exceeds
the threshold. The [isolation test](further.py) excludes a possible
competing gain through the measured hit. Keep earlier and additional
archives separate in the [results](moving.json). Across both, the two
examples score identically. These scores use the original matched
random streams. The [home-addressed control](MATCH_PLAN.md) is
separate. A changed read mask can reassign a random draw to another
home, so a hit after a competing gain cannot establish travel time.

| Threshold | Matched / isolated | Competing gain | Censored | Failed preparation |
| --- | ---: | ---: | ---: | ---: |
| $10^{-10}$ | 9,231 / 9,263 | 925 | 18 | 84 |
| $10^{-12}$ | 9,263 / 9,263 | 925 | 18 | 84 |
| $10^{-8}$ | 7,428 / 9,243 | 925 | 38 | 84 |

All 32 primary misses are opening shifts. Of the 9,263 primary
comparisons, 1,619 concern the later exchanges. All 1,619 agree.
This is a retrospective fit to the incidence pattern. The two
schedules were selected by varying sample coordinates under the
angular inequalities for the full L1 layout, including the late
windows. No inference of likely acceleration follows. A much simpler
relay over adjacent vertices has the same bins. Neither the ray
construction nor the incidence counts explain the measured amplitudes.

## Scope and a separating comparison

The stations are test instruments in an unrestricted flat space.
This construction supplies their acceleration without a model of
the devices or the stress providing it. The station surface is
transparent. For example, the loop example's 144° opening ray is
outside that surface at time 3 by more than 0.3 light-period lengths
before reception on the fourth interval. A requirement that the
whole path stay inside a material boundary would rule out this ray.

A further isolated exchange on **write four**, with a 60° detector,
would discriminate these two fixed trajectories and the incidence
account. Their predicted first loop times are respectively **5**
(gain), **7** (loop) and **6** (incidence). These are predictions
of the listed trajectories only. Other acceleration schedules
remain free. A measured radial acceleration, redshift or independently
ranged path would constrain those freedoms. The significance for
gravity depends on identifying the source of the measured responses.

Run `python -m model.candidate_laws.unison_latch.light.windows.moving`
and `python -m pytest model/candidate_laws/unison_latch/light/windows/test_moving.py`
from the repository root.
