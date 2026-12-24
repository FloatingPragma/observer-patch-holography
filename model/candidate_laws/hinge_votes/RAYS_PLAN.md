# Can first signals give a shared distance after allowing local delay?

**Hinge Votes · 1, 2a and 2b · OPH-09 to OPH-11.** The [contact comparison](CONTACT.md) leaves processing and travel times ambiguous. Test a consequence that must hold for a common reversible distance even with that ambiguity. Use local phases and the first signal a home can distinguish. The final law remains open.

## Predictions and preparations

Run two complete spheres with root zero. Use the [supplied disk preparation](prepare.py) from a fresh pilot and a matched quiet release. The controller supplies the correspondence of homes, slots and preparations. The clock gets its own first two deliveries only. Use pilot seeds 14130412 and 14130413 at Levels 3 and 4, centres 63 and 192, chart radii 10 and 16, turns 1 and 2 and marked colours 1 and 2 respectively. Put $h=2,4$ respectively.

Use chart coordinates on orientation zero and the three vectors $(1,0),(-1,1),(0,-1)$. Put the outer receivers at $h/2$ times those vectors. For each of the six signed directions, switch the three incident signs at the home $(h+4)/2$ times the signed vector before a fresh settlement. Never alter a packet. Call the switches on the receiver rays positive and the others negative. Predict the following positions.

* A positive switch first reaches its near receiver at 4, the centre at $4+h$ and the other two at $4+2h$.
* The opposite switch first reaches the centre at $4+h$ and the corresponding receiver at $4+2h$. Predict all other positions using twice the maximum of the absolute coordinate differences and the absolute difference of the coordinate sums.
* On the straight arm between each receiver and the centre, each successive home receives the first change from the preceding one, one position later. Verify this in both directions. Check the first changed replies from the local reflection using only receipts. An incoming change on another lane or a missed change would invalidate this witness.

Run the whole signed repair and wave for each opening with the independent enclosure check. Check the sign intervention and first possible delivery by a second calculation. Use a known gain of one, exact initial calibration, 16 fractional bits and the execution uncertainty. For unchanged clock lanes use the [single contact reader](single.py). At a changed group require at least one compatible lane and agreement among the surviving position estimates. Check all alternatives. If resolution or position recovery fails, report it and keep the original attempt. Do not assign a position from the scheduler.

## Comparison

Suppose that the prepared clocks admit a common constant rate with arbitrary stable offsets. A source may have its own start delay and each receiver a fixed detection delay. Assume the first alarms in this preparation track fastest signals of a stationary reciprocal metric in those units. For an outer pair, take the difference of the two readings for the positive switch near the first receiver. Take the reverse difference for the positive switch near the second. Half the sum is a lower bound on their separation by the triangle inequality. The two switches need no common start. For the upper bound along each arm use the two witnessed transmissions in opposite directions and allow nonnegative processing time. Require the same clock, slot and detector calibration across the releases.

Predict three pairwise lower bounds $2h$ and three radial upper bounds $h$. Check the squared distance inequality in every Euclidean dimension and the equality case of the triangle inequality for smooth travel geometry. Give an independent bound or counterexample. Quantify how much extra timing uncertainty could undo the rejection. Test a surface explanation and loss of directional information. Separate an arrival with limited angular response, local delay and a fastest physical signal. A failure of this reading need not exclude slower waves, another preparation or a continuum limit.

## Fixed higher precision after the first miss

The first execution stopped at the missing alarm from 296 to 201 at 12 on Level 4. Keep every original 16-bit outcome. Inspect the size of the first possible word change against the execution uncertainty. Repeat at a fixed 32 fractional bits with the same releases and add a separate Level 4 preparation with pilot seed 14130414, turn zero and colour zero, otherwise unchanged. Require all tests at this precision on the new preparation too. Do not repair a missed time by substituting the path length.

For the comparison also allow a separate strictly increasing clock conversion at each home, held fixed over the releases. Check whether the endpoint equalities still force the same obstruction. Keep the distinction between an exact reading and an arbitrarily small deviation from an equality.
