# Can the observers measure the shortening predicted by entropy?

**2b · Shared observer geometry.** On a bounded Level 202 opening, observers 13, 47 and 51 see exactly the same full-exposure response to 9 as to 11. A shorter exposure distinguishes the two receivers. The seven observers’ readings rule out using any single conversion of terminal-response distance into proper distance on one Euclidean three-dimensional slice. The records still admit opposite signs for the change in the proper area of the proposed face. [Registered tests](PLAN.md) · [Terminal records](gate-readings.json) · [Flight windows](survey.json)

## What the seven observers measured

On opening 1503 we moved four source grants through all sixteen registered placements. After each clearing, observer 47 admitted 64 ordinary free grants. Replaying the acquisition reproduced every recorded grant before the terminal exposures. The reader matched each issued ticket to the receiving observer’s record up to its exit. Credits in intervals 7, 14 and 43 on 47’s own journal recovered the two source counts, independently checked against donors 0, 2, 4 and 6. [Free-flight records](../../held-books.json.gz) · [Source decoder](../../../six_receivers/clock_area/README.md)

On each continuing bank, the seven observers took turns sending 144 paid inward pulses. The reader checked the opening version of each observer’s journal, matched both ends of every enrolled transfer, and independently counted the terminal receipts. Reversing the order on placements 0 and 11 gave the same counts. All 126 columns (18,144 inward shots) reproduced the earlier response matrix from openings 1501 and 1502. The two repeated surveys test order on the original preparations. [Acquisition](acquire_gates.py) · [Paired ticket reader](read_gates.py) · [Earlier matrix and inversion](../../../README.md)

| Caller | Arrivals at 9 | Arrivals at 11 | First arrival at either receiver, counting inward shots |
|---|---:|---:|---|
| 13 | 8 | 8 | At 11, shot 1–5 |
| 47 | 1 | 1 | At 11, shot 5–34 |
| 51 | 1 | 1 | At 11, shot 5–34 |

Each row covers 18 exposures. In every case, stopping when the first of the two receivers responded left one recorded arrival at 11 and zero at 9. On placement 0, for example, caller 47’s 26th inward shot began at its journal version 4127 and ended at 11’s version 4608. The reader matches these events by their payment tickets. The version difference across two observers has no meaning as an elapsed time. [Exact short exposures](gate-readings.json)

## Why one conversion into spatial range fails

Write `f(r)` for the proposed physical distance of *every* pair with response-distance label `r`. Give the seven observers distinct positions on one Euclidean three-dimensional slice. No assumption about the shape or monotonicity of `f` is needed.

1. All four cross readings between the pair 9, 11 and the pair 47, 51 are 6. Each pair lies in the perpendicular bisector plane of the other pair, so their joining directions are perpendicular. Their two bisector planes therefore intersect along a line.
2. Observers 6, 13 and 28 each have equal readings to 9 and 11 and equal readings to 47 and 51. All three positions lie on that line. Both 6 and 28 are at distance `a = f(3) > 0` from 13. Since they are distinct, 13 is their midpoint. The 6–28 reading is 4, hence `f(4) = 2a`.
3. Both 9 and 11 are at distance `f(4) = 2a` from 13 and `f(3) = a` from 6. Equality in the triangle inequality puts each at the unique point one further distance `a` past 6 on the ray from 13. This would put 9 and 11 at the same position, contradicting their positive separation. [Matrix](gate-readings.json) · [Final coordinate identity in Lean](Height.lean)

A numerical control gives the obstruction a specific failed comparison. In units of 1/13, place 9 and 11 at (±5,0,0), 47 and 51 at (0,±5,50), and 6, 13 and 28 at (0,0,12), (0,0,25) and (0,0,38). One strictly increasing conversion fits 20 of the 21 pair readings exactly. On the remaining pair 6–28 it would give squared distance 650/169, while the actual squared distance in this construction is 676/169. The reader checks all 21. The proof applies to a common Euclidean slice and a common scalar distance conversion. Curved spatial geometries, measurements between differently timed events, or rulers using further records need their own tests. [Exact control](read_gates.py)

## What would turn an area change into a distance change?

Independently range from each of 13, 47 and 51 to both 9 and 11 on the same preparation. If each of the three pairs of **proper ranges** agrees, the apices are distinct, and the three face vertices are noncollinear on a Euclidean spatial slice, the face is the perpendicular bisector of the apex separation `d`. The two tetrahedra have combined volume `V = A d / 3`. Agreement of terminal counts alone leaves every physical range in this argument to be calibrated. [Bisector and volume identities](Height.lean)

At the reference mixture, the [fixed-volume entropy argument](../ranging/source_pair/README.md) requires the sum of the eight odd-minus-even proper-area differences, multiplied by a common positive η, to equal `4 ln(3)`. This requires the count entropy and its first laws on this source variation and the identification of the *whole physical common face*. An entropy maximum at fixed work leaves stationarity in the work-changing direction open. If the two mirrored volumes agree within **each** matched source pair, a strictly larger odd-preparation face forces a shorter odd-preparation 9–11 span. At least one of the eight pairs must shorten. Neither an absolute distance unit nor the value of η enters this sign. [Work and entropy on the same history](../../../six_receivers/clock_area/work_equilibrium/README.md) · [Finite implication](Height.lean)

At the previously illustrated calibration `K = η(cT)² = 8√3 ln(3)`, the earlier within-flight bound on placement 11 leaves at least `(5/2) ln(3)` of the area budget for the seven other pairs on 1503. On these seven, 47’s six earlier timing readings agree within each pair. In units of (cT)², the sum of the seven certified upper caps on their odd areas is `U = 53624093/62500000`. For pair-matched volumes, the fraction shortened equals `1 − A_even/A_odd`. At least one fraction is at least `5/(16√3 U)`, or **21.0285% rounded down**. This is a target for an independent ruler at a chosen calibration. The time bound per credit and the speed bound enter the caps. [Caps and exact arithmetic](gate-readings.json) · [Paired timing receipts and hypotheses](../ranging/source_pair/README.md)

If the area budget still holds independently and each odd/even volume ratio is at most `1 + ε`, at least one pair has `d_odd/d_even ≤ (1 + ε)(1 − 5/(16√3 U))`. At 5% volume uncertainty, the guaranteed shortening falls to 17.0799% rounded down. An uncertainty that changes the entropy budget itself also needs a bound on that change.

The existing free flights permit both area signs even at equal positive volume. For an equilateral face, a side of length L and altitude L/8 enclose the same volume as side L/2 and altitude L/2. Both assignments, including their interchange between source groups, pass the surveyed flight upper bounds with L = cT/6 on all five openings. Each tetrahedron then has volume √3(cT)³/20736. The mirrored pairs have twice that volume. Every rejected scale endpoint has a clock and ticket witness. On opening 1503 the mirrored survey used 3,738 windows on 47, 526 on 9 and 1,213 on 11. The independent apex-clock exchange also gave identical interval pairs on all eight matched placements for both reply settings. Establishing the physical range, matched volume and entropy premises still requires independent observer evidence. [Flight replay](survey.py) · [Apex-clock intervals](apex_clock/readings-1503.json)

Run `python3 -ISB read_gates.py` and `python3 -ISB survey.py` for the two record readers. Run `acquire_gates.py` with the simulator interpreter and `-IB` for a cold replay, and check `Height.lean` in the repository Lean toolchain.
