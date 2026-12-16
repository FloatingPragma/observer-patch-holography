# Does a wider pulse draw the charge inward?

**A brief inward change occurs on all three raw position readings at sweep 41. The change fails the common-strength test.** At sweep 44 the mean shift from blank is **away** from the pulse launch, even for a broad class of unequal holder spacings. This is a test of a material collision as a possible proxy for free fall.

[All positions at 44 and histories of the means](wide_push.json) · [Replay](wide_push.py) · [Independent checks](test_wide_push.py) · [Ruler and time implications in Lean](CutRuler.lean) · [Short pulse](first_push.md) · [Local stops without the last eleven layers](relay_slice.md) · [Current on the same release](../row_23/priority_action.md)

## 2a · One release with a separately calibrated source

Use the [200-holder path](../rest_reference/step.json) in its deposited order, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [wiring check](../rest_reference/step.py) verifies the local archive digest and reconstructs the five priority layers and compensating exterior. These are simulated follow-ups. The path, isolation, matched clocks, launches and terminal analyses are supplied.

Start with the lower 5 on positions 116,117 (1512 and 1524) with amplitudes \((1,\pm1)/\sqrt2\) in the aligned preparation. The other positions carry 1 apart from a possible 2. Keep +2 on path links before the lower, −2 afterwards, in thirds. Each exchange moves the corresponding flux. The common electric price is \(796/108\). Away from contact the two letters turn independently. On a shared link use **one** registered turn. No report triggers a later operation in the flight.

Use the E part of the [centred signed pulse](single_stop.md), width 1/80, N = 960, at its 360 appointment. The isolated companion D is unread. Write X for the E by D occupied amplitudes relative to blank. Orthogonalizing the D columns leaves a 404 by 23 array Y with \(YY^\dagger=XX^\dagger\). Keep all 23 terms. With \(b=\|Y\|_F^2\), launch blank with probability \(1/(1+b)\) and each normalized column with probability equal to its squared norm divided by \(1+b\). The E measurement on separate copies gives

\[
 c=.8734593744,\qquad (M,E,P)=(27.62439,13.81219,6.907216).
\]

Translate the tap cell to \(116-2d,117-2d\) at \(d=22,28,34\). Apply the inverse [alignment](../transfer/calendar.py) in the preparation separately on the two supports. A closer trial at 16 would mix them and is excluded by the preparation check. On the three admitted launches the last possible 2 at release is at 102,90,74 respectively. The first possible lower is at 107. Even after a sweep those fronts reach only 103,91,75 versus 105. Thus the lower has **identical** live and blank distributions at release and after one sweep, independently of phase.

Every participating holder counts five continuing writes per sweep, including waits. At the chosen stop each reports whether it holds 5. Repeat without the 2 and keep all trials. Let X(t) now denote the live mean slot minus the blank mean slot. Positive points away from the launch. At the raw stop the charge distribution is read immediately. A second instrument adds the fixed eleven layers of alignment on fresh copies before readout. Those layers are outside the reported flight duration. The [calendar identity](../calibration/INVARIANT.md) gives the aligned distributions by alternating even and odd links. The replay checks the complete live-minus-blank vector at seven stops. An [independent calculation](test_relay_slice.py) checks each arm at 44 for the plus launch at 22 cells.

## What the apparent pull predicts

Test the simple reading \(K_d(t)=d^2[X(t+1)-2X(t)+X(t-1)]\). A common inward inverse square **in this dictionary** requires three equal negative values. It treats the initial cell counts as radii, the sweep as a uniform clock and the whole shift as the response. Scan the 24 common centres 20…43. This is exploratory. The following are calculated expectations for the plus preparation.

| Cells | Raw X(44) in links | Raw K(40) | Raw K(41) | K(41), two-sweep spacing | Aligned K(41) |
|---:|---:|---:|---:|---:|---:|
| 22 | .020954 | .08830 | −.11297 | −.02920 | .00829 |
| 28 | .013237 | .11290 | −.12002 | −.03530 | .01129 |
| 34 | .006779 | .13226 | −.02800 | .01165 | .05758 |

For both phases 41 is the only raw centre with all three signs inward. Neither aligned series has one. Using the same raw positions at 39,41,43 and dividing by the squared interval reverses the far sign. At every tested centre the spread between the largest and smallest products exceeds .008 in each series. A uniform error ε per X costs at most \(4(34^2+28^2)\epsilon=7760\epsilon\) on the spread. An error at most \(10^{-6}\) links per shift would preserve this discrepancy.

## 2b · Can a different ruler or clock rescue sustained inward motion?

At 44 take the change \(B_j\) in the probability that the lower is strictly to the right of cut j, live minus blank. At cut 66, between 2779 and 2776, these changes are +.000485, +.000469 and +.000370 in the plus runs. Across **both** preparations and all three separations the computed contrasts exceed .00013 on cuts 64…80 and −\(10^{-12}\) on every other cut.

Give each link a nonnegative length \(w_j\), fixed across live and blank, normalized to sum to one. A holder's assigned position is the sum of the preceding lengths. Summing the indicators for each cut gives the mean difference \(\sum_j w_j B_j\). If at least 1% of the total length lies on cuts 64…80 and the absolute error per contrast is at most \(10^{-6}\), then

\[
 \sum_j w_j B_j\ \ge\ .01(.00013)-.99(10^{-12})-10^{-6}>0 .
\]

This even allows a detector that only records the side of cut 66. The full guarantee uses simultaneous bounds on the tail contrasts. The tolerances are requirements on systematic and sampling errors. The numerical replay does not establish a shot precision. [Lean](CutRuler.lean) proves the weighted comparison and the clock implication given their inputs.

On **any** common increasing assignment of times to stops 0,1,44 the first secant of the difference is zero and the second is positive. A concave difference would have nonincreasing slopes. This excludes interpreting the whole path as additional acceleration always toward the launch, even allowing zero before arrival and a varying magnitude. The inference uses the exact early equalities from separation.

If the ruler itself changes between trials, a [small change in the assigned lengths](moving_ruler.md) can reverse the six final signs. The finite guide admits spreading, exchange and reflections. A fixed position assigned to each holder need not equal its physical distance in an observer's reconstruction. The pulse is mobile and no stationary source has been established here. The comparison leaves open a gravitational contribution alongside ordinary scattering, a different range observable, or a change in the clocks themselves. OW-26 still needs the source to predict the free-release reading and its independently normalized strength.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.wide_push` at the repository root.
