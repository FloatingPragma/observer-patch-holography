# What can two observers predict without picking a clock rate?

**2a and 2b · Level-indexed repair v0.1.** On four bounded Level 202
openings, Y and Z predicted **32 of 32** later payments and the clock
marks learned on those receipts. Moving the reading one receipt earlier
gave **0 of 32**. Every clock setting in the tested family that fits the
earlier records also fits the later ones. Each delivery takes exactly as
long as the one four payments earlier in its direction, in every such
account. The same family fails on another pair of the same observers.

## The reading we reserved

Use the [original panel](RETURNS.md), rotation one, decreasing priority.
Y and Z are the readers at (−1,−1) and (−2,−1). Count operations starting
at one. A receipt advances the reader’s credit. An issue takes its own
place in the book. The [plan](INTAKE_PLAN.md) used the first 120 operations
at each reader. We then registered Z directly with Y on a matched opening
and extended both books through operation 144.

Take the last four matched payments in each direction. Forecast the next
four by adding 24 to each operation number and 12 to each credit count.
Also forecast that the receiving observer will know the sending observer’s
predicted credit on that receipt. On mask 28, for example, Y’s operation
103 pays Z at Z’s operation 103. The next copy should be 127 to 127.
Z should learn Y64 at Z63. All three labels match. The two readers can
compare the result without synchronizing their starts.

Each mask contributed eight matches. These are correlated returns on a
prepared circuit. Recurrence was the prediction rule. The extra marks
check the same payments. The marks are also exactly the latest source
credits reachable through the 85 retained books. We verified this against
both native registrations at radii 54 and 58 with opposite scan orders,
continuing each to settlement. The acquisition cut of 96 half-services
selects records only.

## Why a clock needs more than a list of prices

On mask 28 four payments give two comparisons in opposite directions.

    Z1 → Y1 < Y7 → Z7
    Y14 → Z13 < Z19 → Y20

Every interval finishes exactly one issue and one receipt on each of
the three doors. At each reader the outgoing hand and balance return
to their starting values. Take any fixed duration per completed operation,
even a different one per door, direction and reader. The first comparison
requires Y’s sum to be smaller than Z’s. The second requires the opposite.
An endpoint correction depending just on hand and balance cancels.
[Adding neighbouring balances](../../three_axes/OUTWARD.md) tests a
different correction. The [replay](intake.py) also checks the convention
of pricing the operation at the beginning of each step, on the pair
(1,3) and (0,3) at operations 6, 12, 18 and 24.

## One extra bit at Y and Z

Did an issue immediately precede this receipt? Count those starts through
operation i as N(i). Assign the date i + g N(i) plus a local origin.
Use the same operation unit and surcharge g for these two readers. Put
h equal to Z’s origin minus Y’s. Other readers need only preserve strict
order. This family is a proposed conversion. No physical duration is
assigned by the law.

| Mask | a | Allowed h |
|---|---:|---|
| 19 | 0 | 3−g < h < 0 |
| 22 | 1 | 4−g < h < 1 |
| 25 | −1 | 2−g < h < −1 |
| 28 | 0 | 3−g < h < 0 |

Thus **g > 3** suffices with separate origin differences. A single h for
all four requires **g > 5** and 4−g < h < −1. These are strict bounds.

To see why, write x = h−a. Subtract the proposed issue date from the
receipt date. In every trial the possible differences are exactly

| Direction | Issue to recorded receipt, in operation units |
|---|---|
| Y to Z | g+x, g+x−1, g+x−3 |
| Z to Y | −x, 1−x |

Strict positivity gives 3−g < x < 0. For each destination operation
the checker follows the signed predecessors through all 85 books to the
latest operation at the other reader. Each increase in this latest index
gives a bound. The only extra upper bound is x < 3+2g, which follows
already. This suffices because a finite acyclic order permits undated
operations strictly between compatible dated endpoints. Sort by precedence
and insert each undated operation between its latest dated predecessor
and earliest dated successor. Unbounded sides allow arbitrary slack.

The region is identical before and after opening the reserved data.
Both endpoints of every repeated payment advanced by 24 operations and
eight intake starts. Thus the common return interval **T = 24 + 8g**
cancels out of the difference of delivery times. The predicted repetition
holds throughout the region. Which duration in seconds corresponds to T
remains open.

## How much of a return could be travel?

Suppose each direction has a fixed transit and a nonnegative variable
delay between issue and ordered receipt in addition to that transit.
The observed spreads force the extra delays to vary by **three operation
units** going to Z and **one** on the way back. This conclusion is
independent of g and both origins within the tested family.

If transit takes the same duration d both ways, the two minima imply

    d ≤ min(g+x−3, −x) ≤ (g−3)/2,     d/T < 1/16.

The last limit is sharp with separate origins on each trial. Choose
x = (3−g)/2 and take g arbitrarily large. Whatever remains after d
can go into the variable delays. There is no positive lower bound on
the transit fraction. The books cannot locate an unrecorded arrival or
supply a length in metres. This calculation is separate from the
[missed-turn test](OPTICAL.md) at B.

## Which other readings defeat this clock?

On increasing priority, bounded 202 mask 28 through the earlier cut,
the same calculation gives 1−g < h < −1. On whole Level 5, decreasing
priority, two inequalities require h > 2−g and h < −1−g. No g works.
At g = 4, testing just the direct payments on each pair with its own
origin difference admits 88 of 111 pairs on each extended bounded
panel and 4 of 111 on that whole-sphere cut. This counts pairs separately.

Even allowing different prices at different readers fails on U and V
on the bounded mask 28. Give each its own origin, positive prices I for
issues and R for receipts and any extra price per intake start. In the
following three matches each sender strictly precedes the recipient.

    U4 → V1       U28 → V25       V6 → U6

Add sender date minus recipient date with weights 6, 1, 7. Both origins
and both intake prices cancel. The result **5 Iᵤ + 5 Rᵤ + 9 Iᵥ + 2 Rᵥ**
would have to be negative. No choice of positive rates or flight
durations can satisfy it. This excludes that conversion on these
readers. A clock using more history or other measured inputs remains
possible.

Run `python -IBS intake.py` on the [new books](intake.json.gz) and
[earlier books](returns.json.gz), or `python -IB intake.py --replay`
to repeat the Z–Y settlements. The [checker](intake.py) verifies both
archives, the control, the path inequalities and the three-payment sum.
