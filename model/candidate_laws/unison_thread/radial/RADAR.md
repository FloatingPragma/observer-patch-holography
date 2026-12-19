# Can two home clocks read the contact order as light cones?

**Neither settled sphere admits the following three assumptions
together.** Give homes 0 and 1279 inertial worldlines in flat
spacetime, let each count equal proper intervals at its own
constant rate, and identify every missing contact path between
their closes with spacelike separation. The contradiction allows
any constant conversion between clocks. It uses no angular map,
vacancy, transported clock or physical distance.

[A three-event check](TOLERANCE.md) sharpens the necessary
tolerance and gives a matching inertial fit on the first sphere.
The same records admit a flat description of **these two chains**
with delays between physical reach and the reported contacts.
The records do not decide the actual delays. This distinction
matters before interpreting a change in timing as gravity.

[Two-clock plan](STATIONS_PLAN.md) · [Witnesses](stations.json) ·
[Long spans and relay comparisons](relay.json) · [Reader](stations.py) ·
[Independent sweep](queue_check.py) · [Finite proof](Radar.lean) ·
[Timing of the vacancy](TIME.md) · [Tests](test_times.py) · [Replay](REPLAY.md)

## 1 · Reconstruct the order, without timing a message

Use all active closes in the [same two complete histories](README.md).
A home receives both inputs to each of its three contacts in
the delivered order, including contacts with no transfer.
Keep local order. These relations define the **tested contact
order**. They describe access to inputs. No assertion that a
particular signal propagated at every opportunity enters the
construction.

For every close at one home record $p$, the last ancestral close
at the other home, and $f$, the first descendant there. Home 0
reads its complete sealed copy. [One sweep](order.py) takes the
maximum of the two incoming labels at a contact, and sweeps
backwards with minima for future labels. [A second sweep](queue_check.py)
takes home 1279's delivery and matches one pair of exposed slots
at a time. The arrays agree exactly. In both, a reference can
use its own opening at zero. The finite histories censor missing
ends. Do not use closing seals as later contacts.

## 2a · What a faithful interpretation would predict

Use one local active interval of the reference as the time unit,
$\pi/(6\log3)$ in the supplied modular convention, and light speed
one. The reference chart is inertial. At the remote event let
$P=t-r$ and $F=t+r$ be the outgoing and returning light times
on that reference clock. A recorded path requires $p\le P$ and
$F\le f$. The extra assumption that no path means spacelike
separation supplies the **other** sides,

$$
 p\le P<p+1,\qquad f-1<F\le f .
$$

In particular the next reference close after $p$ could not
reach the event, and the preceding close before $f$ could not
have been reached. We use weak bounds throughout.

For an ordered pair of remote events $i,j$, the elapsed proper
time obeys
$\tau^2\le(\Delta t)^2-|\Delta\mathbf x|^2
\le(\Delta t)^2-(\Delta r)^2$.
Thus, with $B=(1+p_j-p_i)(1+f_j-f_i)$,

$$
 \tau^2\le \Delta P\,\Delta F\le B .
$$

More generally suppose each segment has nonnegative increments
and $\delta\tau^2\le A\,\delta P\,\delta F$. Cauchy–Schwarz gives
$\tau^2\le A B$ for the whole span. This is a finite conditional
bound. [Lean](Radar.lean) checks the inertial estimate, bin limits,
accumulated bound, repeated bins and cancellation of a common
clock conversion. An effective metric or accelerating reference
needs its own justified $A$. Setting $A=1$ is the flat inertial
test.

## 2b · Eliminate the unknown clock conversion

Let $c>0$ be the proper duration of one active write of 1279 in
units of a write of 0. If both rates are constant, a span of $n$
at 1279 gives $c^2\le A_0 B/n^2$. A span of $m$ at 0 gives
$1/c^2\le A_{1279}B'/m^2$. Their product must allow one.
The two spans can be at different times. Each witness lists
the remote write and the two reference readings $(i,p_i,f_i)$.

| L3 | Reference | Bounded remote closes | Earlier | Later | Smallest $B/n^2$ |
|---|---:|---:|---|---|---:|
| 1503001 | 0 | 254 | (32,23,43) | (34,23,43) | 1/4 |
| 1503001 | 1279 | 254 | (30,22,39) | (32,22,39) | 1/4 |
| 1513001 | 0 | 4,498 | (29,21,40) | (32,21,43) | 4/9 |
| 1513001 | 1279 | 4,498 | (19,9,29) | (21,10,29) | 1/2 |

On 1503001 this requires $A_0 A_{1279}\ge16$. On 1513001
it requires $A_0 A_{1279}\ge9/2$. Both exclude the flat inertial
value one on this identification. Equivalently, for the first
sphere one direction forces $c\le1/2$ and the reverse forces
$c\ge2$. Each witness is independently reconstructed by querying
the other home alone. Integer comparisons check all competing
spans. The two directions agree on the order exactly,
$f_{a\to b}(i)\le j$ if and only if $i\le p_{b\leftarrow a}(j)$,
where the right side counts launches at $a$ available at $b$.

**Sensitivity.** Widen every endpoint bin by $h$ at both ends.
Each factor of $B$ increases by $2h$. The displayed witnesses
alone require at least 0.5 and 0.3447 write of extra tolerance,
respectively. As a follow-up, restrict the two spans to be long.
The products of the minima with the original bins are

| Minimum span in each direction | 1503001 | 1513001 |
|---:|---:|---:|
| 10 | 0.51653 | 0.76267 |
| 100 | 0.95616 | 0.97990 |
| 1,000 | unavailable | 0.99655 |

The long-span discrepancy is small. At 1,000 writes the two
selected endpoints still need at least 0.5002 write of extra
tolerance per side. Selecting long spans retains the original
single-write bin precision. Coarser timing is a different test.
A [fixed light-time control](test_times.py) with 3.5 writes of
travel and integer reporting passes the product bound.

## How much freedom does relay delay restore?

Drop the assumption about absent paths. Use equal-rate stationary
clocks with free offset. For launch $i$ let $d_i=f(i)-i$. Take
all launches from opening through active stop $T$ in each
direction. Use $T+1$ for a missing future only as its first
possible later label. The two lists include the entire shared
order between these chains, since later local events inherit
earlier ones.

| L3 | To 0, extrema of $d_i$ | To 1279 | Largest static distance in light-writes | Extra wait needed in worst direction |
|---|---|---|---:|---:|
| 1503001 | 8–12 | 6–11 | 7 | 5 |
| 1513001 | 9–12 | 8–12 | 8.5 | 4 |

Let the fastest delays be $a,b$. Set the distance to
$(a+b)/2$ and choose the clock-origin offset $(a-b)/2$ with
the corresponding sign. The two direct travel delays in local
labels are then $a,b$. Add the nonnegative waits $d_i-a$ or
$d_i-b$. This reproduces every reported $f$ and hence every
$p$ through stop. Any larger static distance makes at least one
earliest contact superluminal under these clock assumptions.
A smaller positive distance is possible by adding waits.
For any constant direct delay in a direction, the slowest excess
must be at least the spread in that direction if reception labels
are exact. The displayed waits attain that lower bound here.
For a censored launch take the later of $T+1$ and the nominal
arrival. This avoids assigning negative waits on the final
writes. No post-stop receipt is claimed.

These waits were assigned **after reading the order**. They are
an ambiguity demonstration with no predictive delay law. This
model covers the two home chains only. It gives no clock match
to the moving vacancy and no measured geometry. Measuring where
elapsed time is spent between emission, relay and detection, or
deriving a tight delay bound from the instrument, could distinguish
the two accounts. An order by itself does not supply those data.
