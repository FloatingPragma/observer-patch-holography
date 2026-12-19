# Both clocks on a fresh settled sphere

**A shared order fits in 3+1D. Its simplest clock interpretation fails.**
On the same 953 events one chart gives exactly the contact order.
A second keeps both clocks at one proper unit per write and admits
8,222 extra causal pairs. [Six actual comparisons](CLOCK.md) prove
a conflict even if only the missing comparisons **between hand
readings** must be respected, under the stated metric assumptions.

[Plan](PLAN.md) · [Full run manifest](view/manifest.json)
· [Common records](view/order.npz) · [Selected readings](panel.json)
· [Clock obstruction](CLOCK.md) · [Reproduction](../REPLAY.md)

## 1 · One random start

The [booking](run.py) fixed L3-1663001 before the run. The
[unchanged Thread repair and memory law](../../law.py) ran on all
1,280 homes, first through the pinned Collider kernel, then by an
additional Python execution with a late legal order.
[The runner](../../run.py) compares the entire log, tape and book.
There were 443 active writes, 183 strict repairs and 850,560
appointments. The sphere reached consent. No alternative seed
was used.

| Receiver | Last active write | Last receipt | Seal |
|---|---:|---:|---:|
| 0 | 443 | 490 | 491 |
| 1279 | 443 | 486 | 487 |

At seal **each** has all 20,632 active hand signs and the contact
record. The common active digest starts with `98d9045ceca7ae83`.
The [export](packet.py) checks both deliveries, every word and
its reciprocal, the activation of the hand detector and the
assigned slot order. Each origin's reference clock advances by
$\pi/(6\log 3)$ per active write. No comparison assigns physical
simultaneity to equal journal labels across homes.

## 2b · Predeclared dimension and prediction tests

The [search](read.py) used 7,728 actual hand closes in the first
75 writes. It selected readings at 149 on 18, 747 on 22, 475 on 21,
804 on 24, 445 on 24 and 302 on 25. As in the [first archive](../README.md)
the question is whether either contact path exists, independent
of the polarization of the reading. All appointments, including
unchanged loads, participate. Nothing in the dimension test uses
an inferred carrier position.

**The single-comparison prediction was inconclusive.** With all
256 starts used, the best six sources yielded 62 patterns out of
64. The specified test required 63 to select a unique forbidden
pattern. [Independent traversal](audit.json) found neither 28
nor 35 anywhere in the remaining 567,034 active closes or the
850,560 appointments. No individual prediction is scored.
The two [earlier selections](../SIX.md) reached 63.

The first five sources yield all 32 subsets. [The finite bound](../Dimension.lean)
therefore requires at least three spatial coordinates for a
common exact cone chart. The [integer fits](charts.json)
also establish sufficiency on the stated sets.

| Selected actual readings | Pairs | Directed | Incomparable | Least absolute squared interval |
|---|---:|---:|---:|---:|
| 37, five sources and 32 tests | 666 | 228 | 438 | 1,601 |
| 68, six sources and 62 tests | 2,278 | 1,137 | 1,141 | 394 |

Both integer fits succeeded on the first start. This rules out
a two-spatial-coordinate chart with this exact cone criterion.
It does not rule out a 2+1D field description using a different
relation, or prove a field model for the signs themselves.

## 2a · 2b · Two receivers in one chart

Everything below is a **follow-up** on that same run. The
68-event panel includes receiver 0's first close. Adding all active
closes at 0 and 1279 therefore gives $68+443+443-1=953$ events,
including 115 hand readings. The [tests](test_charts.py) recheck
every pair with integer intervals and full paths through the
other appointments.

| Model on these 953 events | Required directed pairs kept | Incomparable pairs kept | Extra causal pairs | Tick interpretation |
|---|---:|---:|---:|---|
| [Moving second clock](moving-six.json) | 442,111 | 11,517 | 0 | Fitted coordinate spacing |
| [Unit proper clocks](unit-six.json) | 442,111 | 3,295 | 8,222 | Equal elapsed proper intervals, bends supplied |

In the first chart, receiver 0 is at the spatial origin and
1279 follows a timelike path. Receiver 1279 can centre its chart
by translating by its time-dependent position and transforming
the metric along with the coordinates. The two accounts name
the same events and agree on their order. The first point of
1279 has fitted time about −122.4 in this convention, with no
shared time zero or observation fixing that extrapolation.

The spacing matters. On 0 the coordinate intervals range from
0.300657 to 1.658617. For 1279, straight flat proper intervals
range from about 0.00136 to 2.46. The shortest could not possibly
accommodate a full proper tick even by bending the path in this
flat chart. A positive conformal factor could be **supplied**
to set the two proper clocks. For example start with a constant
factor so small that every segment is short of one proper unit.
For each segment add a smooth positive bump supported near an
interior point, away from all other segments. The axis and
traveller stay disjoint as the traveller's first spatial
coordinate stays positive. Each proper duration is linear in
its own bump coefficient. This interpolation has no independently
measured source, energy condition or forecast power.

In the second chart 0 stays at rest. The [fit](unit.py) keeps
the exact 68-hand order and every actual directed comparison
on the enlarged panel. It allows unrecorded possibilities.
Both clocks can have exactly one flat proper unit per tick.
Each consecutive traveller displacement has $L^2=\Delta t^2-
|\Delta x|^2\ge1$ by integer arithmetic. When $L>1$, offset
the midpoint transversely by $\sqrt{L^2-1}/2$ at the same
coordinate time. The two timelike segments then have proper
duration one half each. This supplies 49 within-tick detours
and possible accelerations at joins. Nothing in the data measures
those accelerations. Of the extra causal pairs, 7,851 are between
clock lines and 55 are between hand readings. Those counts can
overlap. They are neither observed signals nor proved minima.

The [four-close result](CLOCK.md#two-absences-are-enough)
shows that at least one extra causal pair between actual hand
readings is unavoidable in a specified class, even if a different
trajectory is used.

## Fits and unsuccessful searches

* With a single receiver fixed on an equally spaced coordinate
  axis, [0](axis-0.json) fits the 37 readings plus its own closes.
  The search did not extend to the 68. The same search for
  [1279](axis-1279.json) gave no fit on either set. Variable
  coordinate spacing worked on [both](lapse-0-six.json)
  [axes](lapse-1279-six.json) separately and on [the smaller
  set at 1279](lapse-1279-five.json).
* The joint search with [two stationary coordinate lines](pair-six.json)
  did not find a fit, even on [the smaller set](pair-five.json).
  [Allowing motion](moving.py) worked on [both](moving-five.json)
  [sets](moving-six.json). The individual and joint numerical
  fits used the round chart as an initial guess. The exact interval
  checks use only the delivered graph and the offered coordinates.
* With the weaker requirement of allowing extra connections,
  neither the [fixed-distance example](delay.json) nor a [single
  move](delay-0-six.json) fit the 68 in the searches tried.
  The [variable path](unit-six.json) succeeded. Requiring
  [every marked comparison](marked-six.json) failed and led to
  the proof. Numerical failures alone establish no obstruction.

## Decision

Keep Thread for the measured connections between transfers,
hands and gauge response. **Change how propagation is tested.**
An available appointment, an actual transferred signal and an
unobserved possible light path are distinct. Before interpreting a
missing path as spacelike, measure whether an observer could
have sent an identifiable signal there. A suitable next comparison
uses a changed local offer, its first distinguishable reply, an
unchanged-route control and both recorded clocks. A geometric
description should predict the reply and clock readings on other
preparations. The [earlier transfer controls](../../one_write/LARGE.md)
identify a route on another sphere. They cannot time this pair.
No particle mass, gravitational source, cosmological expansion
or benchmark status follows from these fits.
