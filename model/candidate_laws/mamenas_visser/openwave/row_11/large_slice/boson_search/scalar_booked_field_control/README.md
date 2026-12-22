# Return the timed field with booked face pulses

Two independently controlled face pulses per booked seam make all eight timed scalar returns match the direct arm's full electric and face readings. Appointment 12 of sweep 1,000 is the latest start that works in this instrument. Starting one appointment later leaves an exact field mismatch on every route. The matched field and total work coexist with a separate controller refund that can still distinguish the paths. [Executable replay](__main__.py) · [Observer receipt](receipt.json) · [Finite response implication](BookedFieldControl.lean)

## Calibrate the booked field controls

Use the original one-unit X source on ports 8 and 9 of owner 6,396,870. Keep the four previously enrolled detours and both launch directions from sweep 996, with their one-hop direct and seven-hop return arms. The 10M replay checks 1,488 sign bits and 240 detector bits. The hops in both arms finish before sweep 1,000. They give equal terminal charges and persistent link increments. Keep the declared field time step of $1/4$ model time unit per booking and the same Coulomb field start in each pair. [Booked static field return](../scalar_booked_return/README.md) · [Timed field and independent work readings](../scalar_timed_field_return/README.md)

On each internal booking available to the controller, allow a signed pulse on either of the two triangular faces incident to its seam. Calculate the held electric and face response of a unit pulse using the free Ampère update over the remaining appointments. A pulse's three signed seam increments have zero Gauss boundary, so the controller leaves the booked charge readings exact at every step. The executable checks the cell's incidence and curl maps and preserves the same clocks in both comparison arms. The face actuators are supplied with amplitudes fixed separately for each path from its booked drive before terminal readout. [Finite work and sourced field](../../../../../../../../Lean/Geometry/PortChargeMinimalCoupling.lean)

## Test which starts can match the full field

At appointment 12 of sweep 1,000, the seam is 4–5 and its posted byte is `08`. From this appointment to the held read there are 38 independently set face responses. They span all 38 observable directions with zero endpoint charge difference. There are 19 divergence-free electric directions and 19 independent face readings. The executable finds a nonzero full-rank minor modulo 65,537 and verifies the rational solution against every held coordinate. Each route's unique solution in this window uses all 38 pulse settings.

Starting at appointment 13 leaves 36 response columns. They have rank 36 and adding any required route difference raises it to 37. These modular lower bounds reach the respective column counts, giving exact non-membership over the reals as well. Every later start offers a subset of those columns. The scope is the frozen calendar with signed impulses on the adjacent faces of the booked seam. The finite Lean implication shows that a linear field read which vanishes on the allowed responses remains unchanged by their combination. Its nonzero response to a path difference excludes a complete match. [Finite response implication](BookedFieldControl.lean)

## Compare the net work and the separate refund

The corrected return matches the direct arm's full electric and face readings and its net work of $19/60$ model energy units. The source hops still deposit 2.478601–4.053451 units. Independently pairing the face currents with the midpoint field gives controller work of −2.161935 to −3.736784 units. The negative sign records energy removed from the field. The staggered field energy agrees with the sum of the two work ledgers at each booking. The latest-start control uses unrestricted signed amplitudes. Its largest pulse magnitude is 68.300495 and the peak staggered energy ranges from 52.353208 to 6,447.991402 model units across the paths.

The prepared scalar comparison keeps the X tag, scalar flag and both heralds. Copying the matched field and net work gives zero wrong heralds in the ideal record model. Retaining whether the separate controller recovered more than one unit distinguishes the arms and gives a wrong herald on $1/2$ of offers. Across the 16 held direction-by-bank comparisons this gives 28,763–29,329 wrong heralds with X and a scalar flag per 1,048,576 offers. The simultaneous 99% counting radius is 0.002244. [Calibrated scalar herald](../scalar_ordered_ladder/README.md)

The supplied controller gives a constructive timed field match and specifies a separate work record that an observer can still use to identify the route. The original booked rule supplies the calendar and transported references. An attachment to the native charged-current premise needs the live charge and face drives on the same arrival, with a calibrated source and work return. [Finite charged-current condition](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

Replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.scalar_booked_field_control
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/scalar_booked_field_control/BookedFieldControl.lean)
```
