# Can an observer recover the route from the field after the charge returns?

**Yes, over an early interval on all four public L3 histories.**
Hide one choice that sends a charge to its neighbour and back or
keeps it at home. Every later load transfer is the same. Given
the other recorded comparisons, homes 0 and 1279 can distinguish
the routes using only the later field reports as targets. Each
receiver sees one settled history. The sender's local loop meter
alone falls short on all four public histories.

**There is a serious precision limit.** A late test on L3-1804
works in the local executions and fails on the public one.
Its decoder also fails after a one-step change in floating point
precision. The earlier test keeps both controls.

| Question | Evidence |
|---|---|
| Does one journal suffice? | [Masked comparison on four public histories](early/README.md) |
| Does the response persist at the sender? | [Fresh detectors](scores.json) and [local reports](local.npz) |
| Could the difference be a passive free wave? | [Exact quadratic comparison](quadratic/README.md) |
| Could the routes produce identical gravity? | [Conditional stress and focusing tests](stress/README.md) |
| Can the particle alone pay for the field? | [Work on closed trips](../cycles/README.md) |
| How do I repeat the tests? | [Custody, software and commands](REPLAY.md) |

The final law remains open. These comparisons use [Spindle](../../law.py)
as written. They test constraints on candidate 3+1D descriptions.
They do not establish a spatial dimension or a gravitational force.

## 1 · Two paths with one ending

On the [original controlled start](../README.md), setting 000
sends a vacancy through homes 506 and 500 before it returns to
494. Setting 100 gives the shorter route through 489. They
differ at one opening input on 199. Twelve signed currents differ
over 199–201. Both close at the same home on 201. Every
transaction from 202 to consent at 316 agrees. Setting 110 changes
another comparison but has the same currents as 100. The hand's
draw count can change between routes. No hand differences enter
this test.

Each receiver reads the active labels at their origins after
delivery. For 494 the last receipt is at 360 and the seal at
361. For 0 those labels are 363 and 364. The Spindle reference
gives $\pi/(6\log3)$ modular units per active write. Comparing
equal labels across homes is a retrospective convention. It
does not synchronize physical clocks.

### How early can a route affect a report?

Let $C$ denote signed edge by ring incidence and $m_j$ the
size of ring $j$. Use the [balance convention](../../../unison_loom/BALANCE.md).
Write $J$ for the lower home's signed gain, $D$ for electric
close and $Z=(2\Im A-3\Im B)/5$ for a loop reading. In the two
pilot histories only, each meter error is shared. Subtraction
cancels those errors. In the difference,

$$
\Delta D_t=\Delta D_{t-1}+\Delta J_t-C\,\mathrm{diag}(2/m_j)\Delta Z_t .
$$

The cumulative source is exactly $-C_{136}+C_{297}-C_{444}$,
where subscripts name columns. The [readings](scores.json)
satisfy cumulative balance within $2.33\times10^{-13}$.
The divergence of the difference from close 201 onward is
below $2.25\times10^{-13}$ at every home. This is a circulating
response. A closed charge count misses it.

The ring graph has a node for each corner and a link for every
contact. The field step reads rings before changing links.
A changed current at $(e,t)$ can affect the close on $e$ at
$t$ and an incident loop at $t+1$. Each subsequent step can
cross at most one more ring link. Take the minimum of
$t+1+\mathrm{dist}(e,j)$ over **all** changed currents, using
the nearer endpoint of $e$. That bounds the first possible loop
response at $j$ from below. A close can respond at either
incident loop bound or to its own changed gain.

All 134,421 earlier loop vectors and 401,364 earlier closes
agree exactly in the pilots. On the first allowed label, 639
of 642 loop vectors and 1,738 of 1,920 closes differ. Only
234 and 618 respectively differ by more than $10^{-9}$.
These are tests of dependence with common draws. They give no
measured light speed or detection precision.

## 2a · Can fresh meters see the difference?

The [plan](PLAN.md) preceded the three new full runs. The pilot
difference $d$ supplies a direction only. For each channel and
window, concatenate the reports. With independent new readings
$Y_A,Y_B$ from the two routes, use

$$
 z=\frac{d\cdot(Y_A-Y_B)}{\sqrt6\,\|d\|}.
$$

Each scalar instrument error has variance three. Conditional on
the chosen settings and the pilot, equal means give unit normal
noise. The two independent arms are needed for this particular
test. The original pair has shared errors and cannot establish
the precision. A repeat of the shorter route supplies the blank.

| Receiver and meter | 202–217 | 218–249 | 250–284 | 285–316 | All 115 | Late blank |
|---|---:|---:|---:|---:|---:|---:|
| 494 loop | 7.86 | 6.92 | 9.57 | 6.56 | 15.19 | 1.80 |
| 494 electric | 0.68 | 3.14 | 7.81 | 2.10 | 8.33 | 0.70 |
| 0 loop | 2.39 | 3.44 | 7.08 | 6.48 | 10.10 | −0.33 |
| 0 electric | −0.96 | 0.97 | 1.34 | 3.52 | 3.64 | 1.23 |
| Distant loops | −0.54 | 13.74 | 75.74 | 83.82 | 113.80 | 0.58 |
| Distant electric | 1.92 | 7.62 | 51.00 | 58.85 | 78.24 | 1.13 |

The local choices are three rings or three incident contacts in
that home's packet. The distant sets have 333 rings or 949 edges
at least ten corner steps from all changed currents. The five
standard error threshold is exploratory. Neither the earlier
windows used as blanks nor repeated settings cross it. No
observed route difference misses its predicted projection by
five standard errors. These windows overlap. For the 494 loop on
285–316 the lower bound on the norm of the mean difference is
$(6.5586-5)\sqrt6>3.81$ in raw detector units. The planned late
electric contrast there is inconclusive.

The [reader](listen.py) also scores each single fresh history
relative to the pilot midpoint. The average of the two pilots
retains their common error. Averaging over that error gives
variance six for a fresh reading minus that midpoint. Expected
scores are $\pm\|d\|/(2\sqrt6)$. The single scores share their
calibration. None of the three single late 494 loop scores
crosses five. Using all 115 labels they are 8.75, −6.44 and
−6.65. These use a supplied calibration from other runs.
The [separate masked decoder](early/README.md) removes that input.

## 2b · A clock test of purely prompt propagation

Suppose the different currents are confined to the two causal
trips that have both ended at reunion $R$. Assume a common
geometry and source correspondence, equal other inputs to
the effective field, and an instantaneous point detector at
494 on a timelike clock. Let $P$ be a later detector event.
Every changed source event $S$ then satisfies
$S\preceq R\ll P$, hence $S\ll P$. No $S$ lies on the
boundary of the causal past of $P$. A response supported only
on that boundary predicts zero difference. This implication
uses the local clock order even if no distant clock offsets
are known.

This excludes that joint reading at the achieved precision.
[Direct and delayed propagation](https://doi.org/10.12942/lrr-2011-7)
give one motivation for the distinction. Retarded Maxwell
propagation in unbounded flat 3+1D with no additional source
has only direct support. On a common conformally flat patch
with the same causal boundary, four-dimensional conformal
rescaling leaves the Hodge star of two-forms unchanged. A
change of scale alone cannot add the missing response.
The conclusion requires the patch to contain the propagation
region without reflections or other arrivals.

A physical aperture spanning neighbouring stations can sample
other events. Rays past caustics, reflected signals, scattering,
a medium with memory, a detector with storage, a continuing
source or a change of geometry can also leave a signal. Even
in this law the link memory continues to evolve nonlinearly.
An observed delay alone does not measure curvature. The [charge
and stress test](stress/README.md) asks separately what would
follow if these readings came from the same physical field.
