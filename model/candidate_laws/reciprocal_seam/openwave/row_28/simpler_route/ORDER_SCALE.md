# Does the 3+1D order fix the vacuum scale once the clocks are granted?

**No, even within the positive de Sitter family.** The deposited
19-event Level 202 interval of observer 0 has 81 directed
timelike pairs and 90 spacelike pairs in its nonplanar chart.
Start with the verified archive order, not a new set of relations
invented to get the result. Keep the same station IDs and the
same proper Planck time on each of the individual static station
clocks. There is a continuum of positive de Sitter radii that
give every one of those comparisons. This is an exact
identifiability control, not a different native-law run.
[Earlier audited causal relation](../../../observer_tests/causality/CAUSAL_READING.md)

## Two geometries, the same clock interval labels

Measure lengths in $ct_P$ and times in $t_P$, and write $h=H t_P$.
For a de Sitter static comparison there is an optical radial
coordinate $s$ in which the physical metric is the positive
conformal factor $\operatorname{sech}^2(hs)$ times the metric
with time part $-dt^2$ and spatial part

$$
ds^2+\frac{\sinh^2(hs)}{h^2}\,d\Omega^2 .
$$

Use the previously checked nonplanar spatial points as optical
polar positions $s=|x|$ with direction $x/|x|$. A clock held at
one of those positions has $d\tau=\operatorname{sech}(hs)\,dt$.
Thus the station's local mark $v$ is assigned the chart coordinate
$t=v\cosh(hs)$. For each $h$ the mark gaps are exactly one
proper Planck time on that station. The assignments give explicit
comparison geometries, not a global native schedule. They do
not preserve additional still-unmeasured cross-clock lapses
or travel durations. [Static optical geometry](https://arxiv.org/abs/0809.1571)

Let $D$ denote Euclidean separation of two optical-coordinate
points and $s_{\rm max}$ the largest optical radius of any
sampled point. The static optical distance $d$ obeys

$$
D\le d\le D\,\frac{\sinh(hs_{\rm max})}{hs_{\rm max}} .
$$

For the lower bound, the optical metric dominates the flat
spatial comparison in those radial coordinates. For the upper
bound, the straight reference chord stays in the convex ball
of radius $s_{\rm max}$, and the optical factor nowhere exceeds
the outer factor in that ball. In the static domain, an optical
distance smaller than the directed time gap gives a timelike
pair. A distance greater than the absolute gap gives a
spacelike pair. This order comparison uses no false association
of a forwarding service with prompt flight.

For $0<h\le1/32$ the verification bounds $\cosh(hs)$ and
$\sinh(hs)/(hs)$ with exact rational Taylor remainders. It
checks all 171 margins against the closure of the source
journal itself. All 81 directed timelike and 90 spacelike
labels survive on that whole interval. This is stronger than
checking whether two programmed relay traces coincide. It tests
actual metric causal labels and the local proper tick assumption.
[Exact enclosures and named event IDs](order-scale.json)

## What this leaves for OW-28

The capacity theorem gives the fixed Level 202 prediction
$h_* = 2^{-202}\sqrt{\pi/(5P_\star)}$. Since $P_\star>1$ and
$\pi<4$, both $h_*$ and $2h_*$ lie strictly inside the tested
interval. Their vacuum coefficients differ by a factor of
four. The common causal reading and exactly equal own-clock
steps cannot distinguish them. This is a conditional control
within the de Sitter comparison class. It does not admit the
calibrated Level 202 screen as the horizon of both metrics or
claim that the law produces both metrics.

The missing test is scale-sensitive and on the same observer
description. Prove that the already calibrated screen or
recoverable record capacity is exactly that observer's
horizon on the established vacuum branch, or check a held
physical reading that would distinguish the capacity prediction
from its alternatives. It takes no new fit to $\Lambda$.
Measuring rapid causal growth, expanding the finite archive or
identifying the previously tested travelling clock is not
independently necessary for the static benchmark.
[Capacity implication and scope](../fixed_capacity/README.md)

```sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.simpler_route.order_scale --verify
```
