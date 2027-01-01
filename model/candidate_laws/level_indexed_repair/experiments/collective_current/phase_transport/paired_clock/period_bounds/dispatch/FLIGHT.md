# Can one flight duration distinguish the clocks?

**Level-indexed repair v0.1 · 2b.** On the [same four bounded 202 trials](../README.md),
suppose every payment between B and U, U and V, or V and A takes one
positive duration d from issue to receipt. Use the same d both ways on
all three links and across the four trials. This covers **226 payments**.
Other payments can take different durations. This is a proposed calibration.
The books record the payment order and leave the flight durations unknown.

* With the original twelve-gap hypothesis, the sharp range stays
  **5/6 < P_B / P_A < 11/9**. The unknown d can vary between calibrations.
* With periods P = 24, uniform gaps of 2 at B and C, and any of the four
  [spacing proposals at A](../../return_phase/SPACING.md), the sharp answer
  is **0 < d/P < 1/48** for each proposal. Even a separate measurement
  anywhere inside that interval would leave both the uniform and unequal
  A clocks possible on these three links.

## What changes when every retained link has the same flight?

Extend the hypothesis to all [8,436 internal payments](ALL_CONTACTS.md).
Allow the periods to vary again, retaining only A’s and B’s respective
gaps across trials. The sharp interval shrinks to **5/6 < P_B / P_A < 17/14**.
Both orderings of the periods still fit.

Run `python3 -IBS all_periods.py`. The [check](all_periods.py) uses six
readers, A, B, U, V and the readers at chart positions (−1,−1) and (−2,−1).
For example, two successive issues now put their destinations’ receipts
in the same order. A weighted sum of strict comparisons cancels the flight
duration, origins and phases, leaving 34 P_A − 28 P_B > 0. The original
lower bound still applies. Across all 85 books, dates at both limiting
ratios with d = 0 and strict dates at equal periods with d/P = 1/120
give every interior ratio by the interpolation below.

## A test using six payments

Subscripts count receipts in the named reader’s own book. On mask 19
the payments from A after 15 to V at 15 and from V after 16 to U at 15
give A₁₅ + 2d < U₁₅. U’s receipt 16 came from a payment B issued between
B’s receipts 15 and 16. This gives the first line below. On the return, B after 21
pays U at 20, U after 21 pays V at 20, and V after 21 pays A at 21.

    A₁₅ + 2d < U₁₅ < U₁₆ < B₁₆ + d
    B₂₁ + 3d < A₂₁

Thus 4d < (A₂₁ − A₁₅) − (B₂₁ − B₁₆). Each of A’s four patterns
gives 12 for the first interval. B gives 10 for the second. This excludes
d ≥ 1/2, or d/P ≥ 1/48. No assumption about U’s or V’s spacing enters
this exclusion. The same subtraction with a separate reciprocal duration
per link cancels the B–U duration and bounds the sum on A–V and V–U
strictly below 1.

## Why these bounds can be approached

Run `python3 -IBS flight.py` here. The [integer replay](flight.py) uses
the original 85 books and positive reports per trial. It matches every
issue on the three links to its delivery by directed ordinal. Set that
issue’s date to delivery minus d. Each book must put receipts and dated
issues in strict order. Between them place any undated issues in order,
before their matched deliveries, as in the [dispatch test](README.md).
The replay checks each such upper bound against the preceding dated event.

For the period comparison the [original bounds](../README.md) still apply
because the equal flight condition only adds constraints. At each limiting
ratio the replay constructs dates permitting equality with d = 0. It
also checks both limiting flight durations for each fixed pattern and
strict dates at d/P = 1/96 for all four. Even A, B and C can retain their
respective dates across trials in these constructions. Normalize P_A to
one. Mixing either limiting assignment with any positive share of the
appropriate strict one preserves all strict orders and positive flight.
The endpoints are limits only. These checks establish compatibility and
an upper bound under the proposed delay rule. They leave the physical
calibration of the observers’ clocks open.
