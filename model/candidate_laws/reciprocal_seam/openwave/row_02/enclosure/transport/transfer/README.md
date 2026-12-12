# A transfer into an empty receiver with no pulse left over

**The single arrives at 1553777122. Its three positive suppliers stay put. A comparison of early and late arrival resolves a stationary energy difference of either sign.** It gives zero when the source and receiver have equivalent surroundings. On this apparatus the comparison measures the work of relocation. The source loses the same single the receiver gains.

[Measurements](readings.json) · [Replay](measure.py) · [Independent oscillator](test_oscillator.py) · [Minimum proof](bounds/README.md) · [Closed circuit](../README.md)

## A charge moves by two contacts

Use the twelve contacts of the [circuit](../readings.json) at Level 202, release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Number the ring from 0 to 5 starting at 1553777120, then 1553777123 and 1553777122. Give each outward leaf the number of its contact on the ring. The archive supplies these enrolled contacts. The stocks, initial field, exchanges and interference comparison are fresh simulations.

Prepare a negative lower at 0 and vacancies at the other five ring addresses. Put one positive colour at each of three specified leaves and neutral uppers at the others. Repeat with uppers in the five vacant seats. The two preparations give identical electrical traces. On separate copies a load reading distinguishes the empty receiver from an upper. At arrival the receiver reads a single and −3 electric thirds. A lower stays single on contact with a vacancy. A double of the same charge would split there.

Start with zero face mean and a stationary electric gradient. Move the single three links forward, wait, four back, wait, then three forward. The two endpoints of each booked exchange report opposite changes. The net material writes are +3 at the sending ends of links 0 and 1, zero elsewhere. No positive stock moves. The receiving lower stays put under further ordinary contacts. The two waits are field advances on the declared record clock. Exchanging stocks while the field is parked supplies no elapsed time.

Write S for the sum of the six directed electric readings and B for the magnetic reading. Starting at (0,0), the successive blocks and waits give

    (9,0) → (3,−3) → (−9,−3) → (−9,0) → (0,0).

Thus the end readings are exactly the gradient for a lower at 2. Two direct exchanges give the same occupancy but leave S = 6 and an extra 1/6 in circulation. The [integer proof](bounds/README.md) allows arbitrary waits. A net one-link transfer with exact cancellation is impossible here. Two links require at least ten exchanges and two waits. With leaves 024, the peak is at least 11/18 and this route attains it. The controller temporarily provides 5/12 above the starting 7/36.

## Leave the suppliers in place and change only the arrival time

Compare an early transfer followed by n waits with n waits followed by the same transfer. Keep the scheduling alternatives coherent, including the work source, and use separate copies for the path readings. A common initial free step follows the preparation. For a control add a circulation of +3 or −3 on every ring link before this step. All three incident fields give the same result for the ten-exchange transfer.

| Positive leaves | Initial stationary work | Final stationary work | Phase for 1 wait | Phase for 9 waits | Quadrature probability for 9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 024 | 7/36 | 7/36 | 0 | 0 | 0.500000 |
| 015 | 5/36 | 11/36 | −1/18 | −1/2 | 0.739713 |
| 123 | 11/36 | 5/36 | +1/18 | +1/2 | 0.260287 |

The leaf readings fix the branch flows. Integrate the remaining six outward sums and subtract the mean of those six partial sums. This gives the stationary rim readings. Sum all twelve squared readings once and divide by 36 to get W. A free wait advances the gradient phase by −W/3 under the declared clock and action unit. The net displacement of the circulating mode is zero. Its driven phase is common to both transfers, and the same number of free steps acts on that mode in both arms. Consequently the phase of the early arm relative to the late arm is n times (initial W minus final W) divided by three. The predicted visibility is one.

The [ordered displacement calculation](../../../../row_31/loop_phase/loop_phase.py) uses the timed writes, independently of the stationary subtraction. A 48-level oscillator checks all 36 overlaps to within 10⁻⁸. The quadrature probability is (1 − visibility × sin phase)/2. With just two direct exchanges the visibility at one wait falls to 0.975461 and reversing the incident field changes the phase. These are predicted probabilities, with no sampling error assigned.

## What the source contributes

With nine extra waits the occupancy difference, early minus late, is (−9,0,+9,0,0,0) on the six observers' matched clocks. For leaves 024 a trial cost of 1/12 attached only to occupancy at the receiver changes the phase to −1/4 and the probability to 0.623702. Extend that cost to the same lower everywhere and the reading returns to 0.5. The two missing contributions are the local prices at the receiver and the donor. Their difference is accessible under these assumptions. A common cost above vacancy is invisible even with the incident field cancelled. The controls do not establish that the price is zero.

An absolute calibration of one of those prices, or a valid kinematic relation, would break the ambiguity. [Passive recoil](../../pair/recoil/README.md) and [opposite boosts](../../../opposite_boosts/guide/README.md) test those alternatives on different apparatus. The result for the booked transfer gives no free speed or electron rest mass.

From RER with the adjoining Collider and mounted archive run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/transfer
~~~
