# Five orientations on the field clock

**The weighted electric fronts fail the flat calibration on the same five sets of marks.** Even assigning a different positive conversion from squared time to squared range to each of the ten legs cannot make the first two closure tests vanish together.

[Calculation](turned_clock.py) · [Front records](turned_clock.json) · [Direct mirror replay](test_turned_clock.py) · [Five orientations](../row_26/port_turns.md)

## 2a · Time each distinct link

Use the [Level 202 field comparison](mark_fields.md), release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The archive supplies the registration. The electric launches are simulated follow-ups on held copies.

Order each pair of marks by its signed transverse count. In each placement number the bookings \(O,X,Y,Z,P=X+Y,Q=X+Z,R=Y+Z,H=-Y-Z\) from zero. O is report 8054 with senders 1597166799 and 1597170410. The receipt lists every report and the 18 tested chords per placement. Each two-digit front gives the two matching legs in order. A repeated terminal is assigned zero separation.

On each distinct leg use all nine launch and reception slot combinations on separate copies. Use one free field step per continuing write, signed flux launches and electric reception. Record t at the first nonzero transfer in this block. A sender alone can count twice t with a prompt signed mirror. Scan the signs independently and weight by their product. The matched background cancels, and the leading return is the square of the corresponding first tap by reciprocity. This assumes no added processing wait.

All 34 terminals have full local rank. The 106 distinct noncoincident links first respond in 1, 2 or 3 writes on 46, 51 or 9 links respectively. The smallest peak at first arrival is \(2/243\). Error below \(2/59049\) per signed echo contrast separates the leading peak from zero with unit controls. The tests independently evolve all slots through three writes and both mirror signs at a peak slot on each link through its own 2, 4 or 6 write return. No update used the cut exterior. This check ends at those returns.

## 2b · Test the undisturbed range first

The [signed route ruler](../row_26/screen_area.md) gives D, the sum of the two squared count-vector differences divided by four. This is identical in all five placements. For a trial range square D write

\[
 L_{XY}=D_{OX}+D_{OY}-D_{OP}-D_{XY}+D_{XP}+D_{YP},\qquad
 J'=3(D_{OY}+D_{OZ}+D_{OH})-D_{YZ}-D_{YH}-D_{ZH}.
\]

These are \(|X+Y-P|^2\) and \(|Y+Z+H|^2\) for Euclidean offsets. The route ruler gives zero on all four tests. Substituting the **mean of the two squared field counts** gives

| Placement | \(L_{XY}\) | \(L_{XZ}\) | \(L_{YZ}\) | \(J'\) |
|---|---:|---:|---:|---:|
| 1 | 2 | 2 | 0 | 1/2 |
| 2 | 2 | 0 | −1 | −3/2 |
| 3 | 2 | 0 | −1 | −2 |
| 4 | 0 | 2 | −1 | −2 |
| 5 | 0 | 2 | −1 | −3/2 |
| Weights (1,2,2,2,2)/9 | 10/9 | 10/9 | −8/9 | −3/2 |

For the two legs **separately**, \(L_{XY}+L_{XZ}\) is 4 on each leg in placement 1 and 2 on every other leg. Thus any nonnegative weighted sum with some positive weight fails. This covers fixed gains per placement and sorted leg across the chords.

A three-chord control goes further. OX gives ten 2s, OY ten 1s. YP gives nine 2s with one 1 in the second leg of placement 3. Yet OX and YP both require square 3, and OY requires 1. Any strictly increasing function in each input separates the two equal ranges. For **any common** count response with the stated averaging, \(9D_{YP}=8D_{OX}+D_{OY}\). The required values violate this by 2, forcing absolute error at least \(1/9\) on some square in survey units.

Allowing fitted plateaux matters. Discard placements 1, 3, 5. Map counts 0 through 3 to (0,1,1,3) in placement 2 and (0,0,2,6) in placement 4. Sum those responses and average the two legs. This reproduces all 18 squares, losing sensitivity to some changes. The comparison excludes the stated clock conversions. It leaves station-dependent delays, other wave observables and physical geodesic calibration open. No variation of the source or inferred curvature enters the test.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.turned_clock`.
