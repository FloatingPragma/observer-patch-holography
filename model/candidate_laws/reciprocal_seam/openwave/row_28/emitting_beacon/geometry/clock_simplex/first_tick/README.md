# Qualify the first tick in motion

**The running hand crosses the real Level 1 relay wiring, but reads
the same first tick as a stationary hand at equal exposure.**
An independently specified moving reference needs the opposite
bit. This qualifies the measurement method. It does not establish
a proper reading between the two archived events.

## Named gates and a separate timing control

Start at observer 8's record 2 and stop at observer 1's record 6.
The route is 8 → 4 → 0 → 3 → 1. Use the mounted release
20261203-electric-seams-v1 and the Level 1 manifest and journal in
the [custody replay](../two_tick/custody.md). The instrument
executes the commissioned local rearrangements and actual enrolled
gateway swaps with 16, 15, 17 and 15 complete π layers. A
permutation check and an amplitude check independently verify
that the same stock amplitudes arrive after each leg.

This time the carried neutral factor never parks. Use the existing
[running-hand lift](../../../../../row_03/local_clock_fringe/CLOCK_AUDIT.md),
including its declared separate generator and donor calibration.
The hand generator commutes with the one-stock exchange and runs
through all 63 booked layers. Check the split evolution against
the actual two-port joint unitary at the half and full pulse.
The measured phase depends on the exposure sum. That is not
yet a proper-time calibration for a moving observer.

For an independent timing comparator, supply an affine flat
reference. Define a reference station tick by 50 complete slots
and give the rest and moving arms the same programmed 63 slots.
The clock range is tested in a known chart. Neither candidate
Level 1 placement supplies this chart. In the stationary arm,
supply null increments \((63/50,63/50)t_P\). In the moving arm,
supply \((63/250,567/250)t_P\). The reversal swaps the increments.
These have the same station duration and different proper durations.

$$
\begin{aligned}
\Delta t&=(\Delta u+\Delta v)/2=63t_P/50,\\
\Delta\tau_{\rm rest}&=63t_P/50,\\
\Delta\tau_{\rm move}&=\sqrt{\Delta u\,\Delta v}=189t_P/250.
\end{aligned}
$$

The null marks are exact inputs to a synthetic calibration
control. They do not represent a surveyed native null flight or
identify a π layer with a unit of proper time. The elapsed time
origins are local to the reference arms. Even allowing \(t_P/8\)
error, a proper hand yields **yes** at rest and **no** in motion.

## Read the bit without using the known elapsed settings

At each checkpoint sample the two signed phase quadratures
on separate, matched simulated releases. Unwrap the phases
using the declared generator's checkpoint branch. Divide the
total phase advance by a separate one-tick calibration, with a
simultaneous 99% probability bound across both quadratures and
all checkpoints. The bounds below are rounded outwards.

| Instrument comparison | Decoded ticks | First tick at stop |
| --- | ---: | --- |
| Running hand kept stationary for the same exposure | 1.259397–1.260470 | Yes |
| Running hand carried on the named Level 1 circuit | 1.259448–1.260521 | Yes |
| Ideal independently timed rest control | 1.259449–1.260522 | Yes |
| Ideal independently timed moving control | 0.755509–0.756342 | No |
| Ideal independently timed reverse moving control | 0.755538–0.756372 | No |

The ideal comparator demonstrates that a phase readout with
the same measurement resolution can separate the reference
durations. The running carried hand lacks that attachment.
With the same exposure sum its phase repeats the stationary
phase, even with no parked segment. A readout of only that
phase and exposure cannot implement two different proper bits.
An extra input could implement a different instrument.
[Exact reference comparison](FirstTick.lean) · [Counts and provenance](first-tick.json)

This result does not select a geometry. Do not combine the moving
control's synthetic radar marks with the native relay's clock as
though both were observed on one trajectory. The
[paired clock survey](../../../../../row_26/paired_clock_chart/README.md)
also does not qualify a proper carried hand on these endpoints.
The two chart predictions for an independently timed relay
remain in the [broken-path calculation](../two_tick/relay-metric.json).

    OPENBLAS_NUM_THREADS=1 python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.geometry.clock_simplex.first_tick.replay --verify
    cd Lean
    lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_28/emitting_beacon/geometry/clock_simplex/first_tick/FirstTick.lean
