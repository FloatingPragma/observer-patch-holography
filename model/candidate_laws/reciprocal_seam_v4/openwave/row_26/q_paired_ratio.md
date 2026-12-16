# Do the two clocks need the same calibration?

**2a → 2b · Only a relative change matters for this test.** Suppose
the two [neutral hands](../row_27/q_paired_hand.md) run independently
during the interval used for the [optical area comparison](q_ratio.md).
Each may have a different unknown rate. A common exposure may also
vary with the material outcome. Three ratios remove both uncertainties.
This gives a necessary test of the proposed entropy and area assignment.
The recorded visits so far occur with the field frozen.

[Finite inequalities](QPairedRatio.lean) · [Numerical controls](test_q_paired_ratio.py)
· [Two entropy slopes](q_joint.md) · [Clock calibration](../row_27/q_bk_clock.md)

## What to compare

Use the [same prepared release](q_release.md) on the Level 202 r3000
chart, release `20261203-electric-seams-v1`, seed 2026120202, shot 0,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Keep the four recorded closures AD, AC, BD and BC separate. Require the
same conditional readings throughout the launch mixture near equal
weights, so the mean areas are affine in the mixing probability. The hands at
7413 and 7765 use short addresses with 1597170000 omitted. Verify the
field readings on copies with and without the hands. Require the hands
to time the local intervals of the two pilots. Their locations alone
do not establish that transfer.

At entry and exit on fresh copies read the arrival probability p and
the probability p′ with an extra coherent visit (exchange angle π/4).
Form

    z = (1−2p) + i(2p′−1)
    θ = Arg(z_exit conjugate(z_entry)) / 2,    Arg in (0,2π).

This needs a nonzero stable complex gain over the pair, a repeatable
exposure within each word and an independent bound 0 < θ < π. An
extra π is invisible. Fluctuating exposures can change the argument
of the averaged fringe. Let N be the
local duration entering the optical metric. Test the clock model

    θ_jw = g_j τ_w N_jw,            j = Q, BK
    r_w = θ_Qw / θ_BKw.

Here g is fixed by location, τ is common to the two clock exposures
for word w, and all factors are positive. Then r_w/r_AD is the
relative duration ratio compared with AD. A rate varying independently
by site and word can absorb **any** proposed durations. An extra booked
visit per field record would also make this comparison uninformative.

## Put the extra visit at entry

The pilots run between the first and second field records. On the
blank at the second record, 7765→7773 reads 2/81. An exit visit there
would violate the integer handoff. We [checked every incident link](test_q_paired_ratio.py)
for an integer flux across all four blank outcomes. At BK none of
the twelve chart links qualifies at exit, including the ten with both
endpoints in the local registration. At Q one of eleven qualifies,
7458→7470. Four of the five neighbour pilots spoil that exit.

Instead, prepare one extra coherent
visit at the **first** record on one arm and match its preparation time
with a wait on the other. Start counting exposure only afterwards.
Use fresh copies for terminal stock readings. Under a common coherent
exchange U(θ) the input U(π/4)|40⟩ gives the same probability as
appending that visit after U(θ), since the two rotations commute.
No exit exchange is needed. Recording the stock between these visits
would destroy the signed signal.

If the detector has an unknown additive offset, prepare k = 0, 1, 2,
3 visits on separate arms, matching waits. For a common response
p_k = d − A cos(2θ+φ+kπ/2), compare

    p₀+p₂ = p₁+p₃,      z = (p₂−p₀) + i(p₁−p₃).

This cancels d and preserves the same error bound per component.
Require the sign of A and the phase φ to transfer from entry to exit.
The sum check alone cannot establish this. Measuring both settings
with a common phase error at exit would pass the check.

The [control](test_q_paired_ratio.py) checks this on parked fields.
Require the terminal stock detector, unchanged field response and
coherent rotation through the actual pilot interval separately. The
registered [tree releases](../../SPEC.md#what-stays-fixed) supply no
such joint evolution. A different rotation axis can defeat the test.

## The necessary ordering

Keep the optical pilot forms and the conversion of local duration to
propagation length fixed at each site. Then A_jw = a_j N_jw². The
positive factors a_j may differ. In each group X = {AC, BD} and
Y = {AD, BC}, the ratio of mean areas Q to BK is a common constant
times a weighted mean of r_w², with positive weights given by the BK
areas. Use the conditional word probabilities inside each group.

At equal group weights, the entropy derivatives at Q and BK are
+ln 2 and −ln 2. A common positive area coefficient η and stationarity
at fixed proper volume require the Q area to fall and the BK area to
rise as the X weight increases. Thus the ratio must be smaller on X.
In particular,

    min(r_AC, r_BD) < max(r_AD, r_BC).

Equality already fails the strict sign test with ideal pilots. When
the inequality is strict, unknown positive BK areas can favour those
two extremes even with the word probabilities held fixed. Scaling both X areas
by a common factor can then give opposite slopes. This establishes
compatibility of the signs when those area weights are unknown.
It does not establish the measured magnitudes or the physical regions.
If the two clocks can be run only on different copies, require matched
exposure and unchanged preparation throughout that comparison.

## Finite resolution

Bound each r_w in [l_w,h_w]. Allow relative error δ on every pilot
coefficient about its fixed value, as in the [two-face test](q_ratio.md).
The optical area factors at a single word then change the Q to BK
ratio by at most R = (1+δ)/(1−δ) in either direction. Set

    C = R max(h_AD,h_BC) / min(l_AC,l_BD).

Write x and y for the X to Y mean area ratios at Q and BK respectively.
The weighted means imply y/x ≤ C². Put t_j = ln 2 / (2η A_j) using the
mean area at equal group weights. Stationarity requires
x = (1−t_Q)/(1+t_Q) and y = (1+t_BK)/(1−t_BK). For 0 < t_j < 1 the
[finite bound](QPairedRatio.lean) gives

    C > 1,     (t_Q+t_BK)/2 ≤ (C−1)/(C+1).

Thus C ≤ 1 rules out this assignment. Otherwise η times the harmonic
mean of the two areas is at least ln 2 times (C+1)/(2(C−1)).

**Design example.** Suppose both signed hands return π/4 on every
word, with error at most .0005 per probability at each end, visibility
at least .9 and exact branch selection. The angular error is at most
asin(2√2 × .0005/.9) per hand. At δ = 18 parts per million the floor
is **86.22 nats**, compared with 19,254 nats with exact clock ratios.
This is a conditional precision requirement. The field interval and
its physical area have yet to be timed and calibrated.
