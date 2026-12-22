# Can the same source change the readings of two exchanged clocks?

**1 · Scope.** Use the five [relay surveys](../relays/README.md)
and [1240030](../relays/HELD.md) separately. These are retrospective
comparisons on delivered Shuttle records with no added measurements.
Each home advances by the reference interval $\pi/(6\log3)$ per
active write. Receivers 0 and 1279 check the shared reports at
their seals. Use the same [22-label prefix](../hands/PLAN.md) as
earlier hand tests. Some of those signs have been analysed before.
Keep earlier results separate.

**2a · Pairs.** For each label 2 through 22 require a single
exchange between a double or vacancy and a single, with no
other load change on that write at either participating home.
Follow both hands from their own last reset or preparation
through the actual ordered ports and transfer. Classify by
the originating load before travel. One waited at a single,
the other at a double or vacancy. Retain the two signs read
at the destinations. Neither the closing guide nor the hand
outcome selects a forecast. Use the same link calibration as
the [first forecast](../turn_test/README.md) with two independent
implementations and an opening perturbation by one floating
point step. Withhold the hand signs from all predictors.

Use the measured unsigned exposure $U_i(t)$ of the
[stationary comparison](../journeys/HAND.md). For each free
turn at the originating home, average squared opening means
over the three incident edges and up to eight strictly
preceding active labels. Subtract three, clip below at zero
and call this $u$. Use $U=u/(3+u)$, zero on the first label.
A trial changes both free frequencies by the rate multiplier
$1-gU$ for the interval of that turn. Hold the port pulses,
link, reset, outcome measurement and clock reference fixed.
Keep nominal, frozen, uniform half speed, then
$g=1,1/2,1/4,-1/2,-1$. These are clock predictions at the
delivered conditions. No altered histories are measured.

**2b · Decisions.** Score the two signs together and separately
for neutral origin, positive origin and negative origin. On each
survey report nominal over each alternative log likelihood,
conditional on the non-hand records. Reserve 1% across six
histories, four groups, seven alternatives and both directions
plus a two-sided nominal positive-count check per group
(360 comparisons, cutoff $\log 36000$). Preserve comparisons
without enough information. Also report the range allowed on
$-1\le g\le1$ by a continuous likelihood inversion with its
own 1% across 24 groups. Include every interval that could
pass, allowing phase aliases. The [motion test](MOTION_PLAN.md)
uses the same exposure at the relevant origin label.
No identity between this local exposure and gravitational
potential is assumed. The signs after travel include a gauge
interaction even for neutral origins. No purely neutral
in-flight clock is inferred.
