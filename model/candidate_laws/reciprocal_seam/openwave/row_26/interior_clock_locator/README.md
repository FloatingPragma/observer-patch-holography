# Survey the two interior clocks before comparing their rates

Neither Level 202 cut supplies a clock at the centre or quarter-radius location in the tested 98-event chart. This result uses the archived causal dependencies to test events without assigned coordinates, as well as the positions of the 98 events themselves. On an independent geometric control, four surveyed anchors locate a centre clock and a quarter-radius clock using echoes alone. A fifth anchor checks the placement. Only then do the clocks compare the elapsed time between the same emitted marks. The two supplied lapse profiles give distinct outcomes. [Archive windows and clock receipts](receipt.json) · [Finite bounds in Lean](SurveyBounds.lean)

## Does the archive contain an interior event we can use?

Freeze the 98 positions and time coordinates of the existing 3+1D witness. The centre region is the ball of coordinate radius 1/2 from the two-lapse comparison. The two metrics share the same curved spatial part. The length scale lies between $0.999999$ and $1.000001$, and the lapse between $0.9999$ and one. [Existing chart and interior forecast](../paired_clock_chart/README.md#why-the-chart-needs-an-interior-measurement)

Independently reconstruct the 135-event causal order on the mounted radius-3,000 and radius-7,904 cuts and check it against the deposited record. Among the remaining 37 events, test an unknown event time $t$ anywhere in the entire interior ball. If a witnessed ancestor is at time $t_a$ and its centre distance is $d_a$, it gives the necessary lower bound $t\ge t_a+0.999999(d_a-1/2)$. A witnessed successor gives the corresponding upper bound. For the separate faithful-order test, assume incomparable events cannot be linked by a prompt causal path. The straight-line upper bound to any point in the ball then puts $t$ within $1.000001(d_a+1/2)/0.9999$ of the incomparable event's time. Rational outward distance bounds cover every possible position in the ball.

- The 98 plotted events are outside. Witnessed precedence alone excludes **30 of the 37** remaining events. The smallest conflicting lower-to-upper gap in this group exceeds **65.8 chart time units**.
- Faithful incomparability excludes the other seven under the same frozen chart. The smallest gap across the 37 exceeds **95.0 chart time units**. This stronger exclusion depends on completeness of the mapped causal order. An unread signal could leave events incomparable in the journal even if a physical causal route exists.
- No clock position is forced by any of the positive-only feasible windows. This audit covers these 135 events and the specified chart, including its length and time bounds. A different fitted chart or another recorded epoch can require a separate check.

For example, observer 1597173355's record 6 would have to be after its own record 5 by at least the required inward propagation time. It would also have to precede observer 1597173365's record 8 by an outward propagation time. The two witnessed intervals do not overlap. The argument does not require interpreting any missing receipt.

## Survey the location separately from the clock reading

Use the four version-zero chart landmarks **1597173350, 1597173358, 1597173373 and 1597173375** as static anchors in the geometric control. Among the frozen version-zero coordinates they give the largest absolute determinant for the four-range linear inverse. Use **1597173348** only for the held placement check and as the outside clock. The anchor positions are inputs from the hypothesized chart. The archive does not show that five native clocks have independently surveyed these positions.

For each new station let an anchor send a mark, reflect it promptly and measure its own round trip. Divide the return time by two for one-way optical length $L$. The same outside rate applies to both profiles. For Euclidean coordinate distance $D$ and length factors $F_-,F_+$, a straight competitor bounds the flight and an arbitrary path satisfies the lower bound:
$$
F_-D\le L\le F_+D+F_+(1/N_- -1),
$$
where the last term includes at most one coordinate unit of travel inside the changed lapse. This upper bound applies both to the straight guides of the synthetic acquisition and to an independently identified earliest return. Given a measured interval for $L$, invert the inequalities to bound $D$. Subtract the squared distances to anchor 0 from those to each other calibration anchor. This yields three linear equations with interval right-hand sides. Invert the fixed anchor matrix to obtain a position box and then a proper radial interval. The fifth echo enters only after the box is calculated.

The synthetic guide acquisition integrates the curved spatial length divided by the local lapse along each straight guide. In both lapse profiles the inferred quarter-radius interval lies within **0.24954–0.25051** proper chart units. The inferred centre is within **0.00180** proper units of the origin. Both predicted fifth echoes agree with the independently generated held readings. Adding 0.1 time units to the held return makes the survey fail in either profile. The timestamp resolution and the optical guide are control inputs.

## Read the same marks at the three clocks

After the survey, the sender emits two marks separated by 40,000 units on its stationary reference clock. The centre clock, quarter-radius clock and held outside clock each stamp the arrival of both marks. The static propagation offset cancels from each elapsed time. The control rounds the calculated elapsed interval to a 1/32-tick hand and allows 1/16 tick of error. The comparison uses the same calibrated relative time unit at each hand. It does not depend on an SI conversion.

| Supplied effective geometry | Quarter radius, elapsed ticks | Centre and outside, elapsed ticks |
| --- | --- | --- |
| Uniform lapse | 40,000 ± 1/16 | 40,000 ± 1/16 |
| Slower interior lapse | 39,999 ± 1/16 | 40,000 ± 1/16 |

For the slower profile, the survey alone predicts a quarter-to-centre ratio between **0.99997489 and 0.99997510**. The clock reader gives **0.99997187–0.99997813** and excludes one. The outside comparison encloses one on both arms. The slow-arm decrease is an outcome of timing the supplied metric. Nothing in the native field or repair replay generated that lapse. The control checks that a separately surveyed position and a held outside clock can resolve the concrete curvature ambiguity without fitting either position or time using the expected shift.

The native test needs an added clock position or an independently surveyed path inside radius 1/2, with the same identified marks timed by the calibrated local hand. The tested archive does not supply that experiment. A live interior reading would decide between these two effective descriptions. To credit the gravity rows, the response must still be attached to the weighed source and an independently fixed ordinary coupling.

## Replay

From the research checkout with both mounted cuts, then from the Lean directory:

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_26.interior_clock_locator.locator --verify
lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_26/interior_clock_locator/SurveyBounds.lean
~~~
