# Can one clock test distinguish two energy proposals?

**2a and 2b.** Reader B can fit two [proposed schedules](../../../three_axes/contacts/README.md)
to its receipts. The two schedules agree on B’s intake closes.
Reader Z distinguishes their timing requirements when the receipts
within an intake carry separate dates. This test uses B and Z on the **same** bounded
Level 202 records, masks 15 and 31, original decreasing priority.
It does not identify them with the X and Y experiment. Only the
[criterion for clock variation](README.md) transfers.

## The observed comparison

At B = (−2,0) and Z = (−2,−1) the operation numbers below include
issues. Arrows mark payments. Both panels give this path twice,
with every index increased by six the second time.

    B3 < B5 → Z3 < Z5 < Z6 < Z8 → B7

B3 and B7 are **receipts** three and four. B5 is an issue.
Z3, Z5 and Z6 are receipts one, two and three. Z9 is receipt four.
The [reader](mario.py) checks every match and verifies that the
operations from Z3 through Z8 have six distinct direction and door
answers. B3 through B5 have three. So do Z6 through Z8.

Normalize the proposed span L of three B receipt gaps to three
time units. Let w be the first gap after B’s third receipt. All
dates in this comparison respect the matched payments strictly on
one additive scale. There is no observer-independent clock reading.

| Proposed B gaps from receipt 3 | w | J must exceed, only B’s receipts fixed | J must exceed, B issues fixed too |
|---|---:|---:|---:|
| 1, 1, 1 | 1 | 1/2 | 3/4 |
| 1, 2, 1 in proportion | 3/4 | 5/8 | 13/16 |

For the last column use the [specific 12- or 16-step schedule](../../../three_axes/contacts/timing.py)
at B. This spends half the short interval before B5. For both
columns J limits the other readers’ deviations from their own
straight-line dates, in their own mean steps.

### Two readers suffice for necessity

Take W = w in the first test and W = w/2 in the second. Z’s first
three receipts fit strictly inside W. The interval between its third
and fourth receipts must exceed 3−W. If g is Z’s proposed mean step,
then

    (2−2J)g < W,      (1+2J)g > 3−W.

If g ≥ 1 the first inequality forces J > 1−W/2. If g ≤ 1 the second
does. No choice of Z’s rate or origin avoids the bound.

The limits are sharp over the **whole 85-reader comparison**.
The checker extends every schedule at each limiting value using
weak order, including all edges and registered marks. Every larger
J gives slack on the other books. The exact B dates already increase
strictly, so one can insert all remaining operations in order. Both
equal steps and the earlier 75:74 assignment work at these limits.
Without fixing B, even the earlier trial rates allow J just above
145/298 on these two preparations.

An independently established tolerance of, for example, 9/16 would
allow the first receipt schedule and exclude the second. It would
exclude both particular issue schedules. This example is a decision
threshold. No instrument here supplied that tolerance.

## What a closed quantum description would cost

Now require separate autonomous predictors at B and Z with fixed
measurements, time-independent Hamiltonians bounded below and
certain answers at the tested dates. Retain one predictor per
reader through the repeats. Use the same duration conversion in both
predictions. Write eᵢ = EᵢL/h for mean energy above the lower bound in
units of h/L. The [sharp-answer theorem](../../../three_axes/contacts/SPEED.md)
requires a span of at least 3(n−1)²/(2n eᵢ) time units for n distinct
answers, for n from two through six.

B3 through B5 and Z3 through Z8 lie inside w. Therefore

    2/eB + 25/(4eZ) < w.

For the **clock variation**, remove B3 through B5 and Z6 through Z8
from the available width for Z’s first three receipts. The same costs
extend the lower bound on Z’s next gap because the next B payment
also needs its two prior intervals. Thus W = w−2/eB−2/eZ in the two
inequalities and

    J > 1 − w/2 + 1/eB + 1/eZ.

If B’s issue dates are already prescribed, use W = w/2−2/eZ instead.

| B schedule | At least one of eB and eZ must exceed | With B issues fixed, eZ must exceed |
|---|---:|---:|
| Equal | 33/4 | 25/2 |
| Short, long, short | 11 | 50/3 |

These energy bounds are necessary. We have no construction attaining
them simultaneously. Strict signs use strictly increasing common
dates across payments. A comparison using lengths of separate proper
paths would require [additional assumptions on detours](../../../three_axes/contacts/RECEIPTS.md).
An open device driven by its neighbours need not be a closed predictor.
Neither its isolation nor an energy reading independent of its timing
has been established.
