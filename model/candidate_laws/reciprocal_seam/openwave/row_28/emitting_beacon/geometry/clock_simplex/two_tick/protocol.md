# What would qualify the second-tick comparison?

The test starts at observer 8’s second local commit and stops at
observer 1’s sixth local commit. Observers 0 and 4 can compare the
same identities. The clock would run on the trip itself. Counting
the intermediate book versions or service appointments is a
different operation, even if the endpoints and tag custody agree.
[Frozen event pair and endpoint predictions](../held-arm.json)

## What the current hands establish

The older transported three-port hand returned its orbital phase
coherently but did not advance during its booked transfer. It
measured the remote dwell and matched a parked control at reunion.
The running-hand correction adds a two-level factor and a generator
that commutes with the material exchange. Continuous evolution of
that instrument is real on its declared Hamiltonian. It advances
according to the *supplied exposure*, just like its stationary
companion. The coefficient is calibrated from a Mamenas–Visser seam
turn under a declared exposure identification. This is not a
source-derived clock measuring the proper duration of this Level 1
flight. [Transport and parked control](../../../../../row_21/signal_order/CLOCK_SIGNAL.md)
· [Commissioned running-clock audit](../../../../../row_03/local_clock_fringe/CLOCK_AUDIT.md)

For the running hand, a booked material swap at elapsed exposure
$p$ acts as $S\otimes e^{-ipK}$ in the tested one-load sector.
An ordered sequence acts on the hand by $e^{-iK\sum_i p_i}$.
Thus preserving the exposure sum preserves all that hand's phase
readings, regardless of the route. Preserving just the stock
permutation gives no such protection: a dwell or a separately
controlled pulse can change the exposure sum, and parking changes
the phase without breaking tag delivery. A successful wait control
distinguishes an apparatus that runs from one that only stores a
phase. It does not establish proper time.

A wait that really changes the travelling path can change its
proper duration. For a service-only wait control, first latch the
clock at the authenticated stop event and only then postpone the
reply, or otherwise demonstrate that both physical endpoints and
the path stayed fixed. Do not require invariance under an actual
new clock journey.

The stipulated one-Planck-time local commit clock remains the
convention for observer 0’s own book. It does not identify the
exposure on a distinct carried register with elapsed proper time
between two other observers. [Clock units and the scope of native phase measurements](../../../../../../clocks/UNITS.md)

## The bit has an asymmetric interpretation

On an affine Minkowski chart, go to the inertial frame in which
the two endpoint events lie at the same spatial position.
Each future causal leg of any actual clock path has
$\sqrt{\Delta t^2-\lVert\Delta x\rVert^2}\leq\Delta t$.
Summing gives at most the full endpoint duration in that frame.
The straight timelike interval is the maximum, not a generic
elapsed reading for a path that visits relays.

| Independently qualified reading | What follows for the two fitted charts |
| --- | --- |
| **Yes**, the clock reaches two ticks on a future causal route with at most $t_P/8$ overread | The particular planar chart is excluded, even if the route was not geodesic. Its geodesic duration is already below $2t_P-t_P/8$. |
| **No**, but no independent bound on path loss | Neither chart is excluded. A detour can shorten the reading in the rank-three chart. |
| **No**, with at most $7t_P/16$ loss relative to the rank-three straight flight and at most $t_P/8$ underread | The particular rank-three chart is excluded. An actual straight flight gives the stronger zero-loss bound. |

For an explicit negative-bit control in the rank-three chart,
split the endpoint rest-frame time into two equal coordinate legs
and move the midpoint transversely by a displacement of squared
length $33279(ct_P)^2/40000$. Each causal leg then gives a
proper duration $0.9t_P$. The same endpoints give $1.8t_P$ on the
broken path although their straight geodesic predicts $2.563t_P$.
The guard, the control and the finite path bound are checked in
Lean. These are implications of the fitted affine hypotheses,
not clock measurements. [Exact decision inequalities](protocol.lean)

## Smallest independent clock control

Hold the booked exposure fixed and change an **independently
surveyed** clock path. In a flat reference, choose a resting
interval of $2.5t_P$ and a moving straight interval with the same
chart time and spatial displacement $2ct_P$. Its proper time is
$1.5t_P$. The two readings must lie on opposite sides of the
second-tick threshold. A commuting exposure hand sees the same
phase in both arms and therefore cannot pass this comparison.
The constant-units choice does not ask for fractional tick
readouts. Independently bound start, stop and phase ambiguity.

For a positive held result the next prerequisites are an
independently calibrated moving hand and verified causal custody
from the named start to the named stop. For a negative result
also verify free flight or the path-loss bound above. The
reference paths must be surveyed using independent signal and
clock comparisons, not the competing chart being tested.
None of these controls supplies the missing travelled proper
phase at observer 1 from the archived receipt alone.

```sh
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/emitting_beacon/geometry/clock_simplex/two_tick/protocol.lean
```
