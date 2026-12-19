# Who pays for a charge that comes back?

**Homes 0 and 1279 see positive work delivered to the electric
field on closed trips.** On each of four Spindle spheres the
charge can leave a home, pass between many others and return
with the same sign. Compare only trips with a pause at each
end. If both pauses mean rest, and energy depends only on sign,
home and velocity, the particle finishes with its starting
energy. Under either tested work convention, the field receives
more than that particle alone can pay.

This result tests the energy account of a candidate source for
gravity. It leaves open work from a changing background, the
apparatus, or energy stored with the moving charge. The
[gravity implication](../CURRENT.md#the-gravity-test) also
requires physical calibration and null balance.

[Exploration](PLAN.md) · [Reader](work.py) · [Measurements](work.json)
· [Error calculation](BUDGET.md) · [Independent checks](test_work.py)

## 1 · What counts as a return?

Use the four complete, unpulsed L3 settlements of Spindle in
[20261219-settled-v1](../../seal_survey/REPLAY.md). The receiving
homes verify the same deliveries. Each origin uses active write
labels, with $\pi/(6\log3)$ modular units per write under the
Spindle reference. These labels give no elapsed time between
contacts within a write.

Follow the [signed charge](../matter/TRACKS.md) through contacts
with singles only. A meeting with any other discrepancy ends the
identification. Keep a bookmark at the most recent hold at each
home. The first return to a bookmarked home with another hold
and at least one intervening move closes a trip. Clear the
bookmarks and retain that last hold. No transfer belongs to two
trips in this sample. Discard a trip if a move occurs on the
first or last active write. This leaves two electrical readings
of each value used below. A second selection uses the same rule
with three holds in a complete write at each end. It can include
longer trips and overlaps the first selection.

## 2a · Measuring the cost

Assign the work of a transfer using the [central action](../../../unison_loom/ACTION.md#work-and-stability).
The first convention prices the transfer before the loop force.
The midpoint convention pairs the transfer with the average
electric reading before and after the write. Both are derived
work estimates in the action's units. Neither makes the full
nonlinear field energy exactly conserved. The hypothesis tested
here charges that work to the moving particle on those contacts.
No work by the particle is assigned to a hold.

| Settlement | Trips | Moves | Transfer first | Midpoint |
|---|---:|---:|---:|---:|
| L3-1804 | 668 | 2,950 | 118.05 ± 11.09 | 114.46 ± 7.00 |
| L3-2804 | 329 | 1,357 | 39.43 ± 7.52 | 45.98 ± 4.69 |
| L3-3804 | 534 | 2,519 | 90.18 ± 10.24 | 86.41 ± 6.48 |
| L3-41004 | 517 | 2,538 | 116.25 ± 10.28 | 100.50 ± 6.50 |
| External sum | 2,048 | 9,364 | 363.91 ± 19.75 | 347.34 ± 12.46 |
| Complete writes at both ends, external sum | 65 | 1,131 | 48.91 ± 6.86 | 48.14 ± 4.51 |

Errors are one conditional standard error. Each observer has
its own settlement only. The external sums use separate
preparations with independent detector errors. The second
selection has weaker individual evidence. On L3-3804 the two
estimates there are 3.33 ± 3.28 and 9.10 ± 2.13.

Write the energy balance of a trip as $\Delta E=U-W$, with $W$
the signed work delivered to the field and $U$ any other work
entering the particle. A return at rest makes $\Delta E=0$ for
the stated particle energy, even in an arbitrary static potential.
The table therefore estimates the missing $U$ under that hypothesis.
Subtract five standard errors at each price. Both totals in the
last row have lower limits above 14.58 in aggregate. So does
every fixed convex combination of the two prices on these trips,
by linearity. Even allowing a separate constant cost for each
move, hold, trip and write difference per charge sign per sphere
[misses the variation between trips](BUDGET.md#does-a-constant-allowance-per-move-work).

**Control.** On the 1,072 trips that immediately retrace the same
edge on their next move, even arbitrary static edge offsets
cancel. The independent [loop measurement](BUDGET.md#two-move-returns)
gives 0.65 ± 3.42 for transfer first and 13.27 ± 2.54 for
midpoint. The former leaves zero open. The conclusion across
prices uses all trips.

## 2b · Implication for a source of gravity

The [Einstein premises](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L33)
require a conserved total stress, with the same source entering
the entropy comparison. In a stationary reading with conserved
energy, the proposed isolated particle and its assigned transfer
work fail the return test. This does **not** rule out conserved
stress on a time-dependent geometry, a particle that changes
internal energy, exchanges with other fields, or a different
energy calibration. A hold need not mean rest in a different
reconstruction. A useful additional detector would measure that
extra energy independently on departure and return and predict
the signed cost of a withheld trip.

## Replay

Set `L3` as in the [release instructions](../../seal_survey/REPLAY.md).
Both laws use the [file pins](../../seal_survey/pins.json).
SHA-256 of the Spindle manifest is
`92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9`
and of the Loom control
`9e754d7e1162ad799f99fad1c18b4f6a81f94b257eba4a57c7d48bace99fe559`.
Across the matched bookings the hand signs differ. All transfers,
opening, loop and closing readings agree. Count these readings
once. This test cannot select between the two hands.

Run from the repository root. The first command after the
assignment replaces [the report](work.json). The second rebuilds
the trips from local slots and checks the work and covariance
directly from raw meter indices. The last uses included records.

~~~sh
m=model.candidate_laws.unison_spindle.three_station.cycles
python -m "$m.work" "$L3"
python -m "$m.test_work" "$L3"
python -m pytest -q model/candidate_laws/unison_spindle/three_station/cycles
~~~
