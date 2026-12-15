# Two emissions and a return on the current guide

**The first echoes on both sides of holder 7 are unchanged across the entire input code. Two writes later the same detector sees the source.** A time inferred from the centre of the three readings shifts in opposite directions on the two sides.

[Replay](middle_guide.py) · [Exact rates](middle_guide.json) · [Independent check](test_middle_guide.py) · [Clock implication](../row_26/middle_clock.md)

## 2a · What the holders compare

Use the [prepared 24-holder paths](probe_change.md) with zero internal flux, fixed exterior, and colours 1, 2 and 3 of equal charge. Start each simulated trial at release. Alternately serve pairs 01,23,… and 12,34,… . Count continuing local writes including waits and match the appointments by the supplied schedule. No archive or common physical clock is used.

Take the D guide. Allow the all-1 blank and one colour 2 on 10…13, including arbitrary superpositions and mixtures. In one comparison the joint E,D preparation is blank with probability 1−t and has one mark on each path with probability t. The D mark has amplitudes (1,1,−1,−1)/2. On separate copies the two E odd prices are each t/4 and the active exchange generator across the two paths averages 5πt/8 radians at write one. These are the [single current insertion](probe_change.md) and its independent calibration. The full [compact pulse](../row_26/compact_current.md) also needs the temporal envelope, angular guides and coherent field controls.

1. Choose relay 7+d or 7−d on fresh copies, d=1…5. For the right path start at s=1, for the left at s=0. At s and s+2 holder 7 interchanges colours 1 and 3. The relay asks for 3 at s+d and s+2+d on the same trial. On a hit at the first check it immediately changes 3 back to 1. A miss preserves coherence of 1 and 2.
2. Add a reply to the [two-marker comparison](../row_26/fair_markers.md). **Only on two hits**, leave the second 3 in place if enabled, erase it to 1 if disabled. The setting is independent of the results. The other histories continue identically. These local tests and controls fit between writes by assumption.
3. At 7 record whether 3 is present at one terminal write per trial. Compare enabled minus disabled rates over **all** attempts. There is no conditioning on receipt. Repeat for other terminal times.

The two hits require two swaps along each successive link, one for each front, with squared transfer 1/2 each. On the successful paths, the first 3 has either been erased or moved two steps when the second is sent. No initial 2 can reach 7 before write four. The fronts use disjoint contacts while both advance. Omitting either launch kills the double hit. Its probability is exactly \(4^{-d}\).

On two hits only the second 3 remains. The next visit at the relay faces **away** from 7. For earliest return the marker must stay there on that visit, then cross d consecutive links. Each required factor is a scaled isometry on the remaining labels, since the other contact member cannot be 3. Thus the first nonzero enabled-minus-disabled echo contrast is \(2^{-(3d+1)}\) at **s+3+2d**. Earlier contributions cancel. An old marker can reach the sender early in both settings. The replay checks all columns and coherences, with the miss histories eliminated by identical settings. At d=5 a simultaneous absolute error below .000007 per contrast separates the front from zero. This is a resolution target.

## A delay control

At d=1 call the contrasts at the first echo and the next two stops \(R_0,R_1,R_2\). In units of 1/4096 these are

| Relay | First | Next | Third |
|---|---:|---:|---:|
| 6 | 256 | 128 | 64−4t |
| 8 | 256 | 128 | 64+39t |

The excess half-delay \((R_1+2R_2)/(2\sum R_j)\) cancels a common gain. Its derivatives at the blank are −20/3136 and +195/3136 writes. A two-stop version has zero derivative. The rates come from separate terminal trials and do not form an arrival-time distribution. Even the launch phases differ between directions. Colour exchange on a fixed calendar produces this apparent shift.

## 2b · What this rules out

The sent and double-hit intervals each span two local writes. The elapsed count for the second echo is \(2d+1\), including one turn wait. With a common calibrated tick the corrected half trip is d ticks. With different stable units the proper interval ratio need not equal one, but its change is zero. Subtract any turn delay in the sender's units before taking half the trip. Stable delays and ticking on both arms leave the two raw responses zero even though the material action changes.

Consequently these exact fronts with unchanged calibration cannot supply a **nonzero** clock response to this insertion. This excludes that reading only. Unknown sub-write phases, varying service delays or proper tick rates can change the inference. The probes disturb the guide. Its locations have no independently established areal radii or optical identification. The [two-band test](../row_26/middle_clock.md) requires both clocks on the weighed pulse, the spatially weighted interval comparison, and the stated entropy bounds. The supplied guide does not implement this transfer.
