# A local reading that could distinguish two clock settings

**2a and 2b · Bounded Level 202.** Ask U (65158) to compare its own gap
from receipt 25 to 26 with the preceding gap on mask 28. This would
test two proposed settings of a [phase clock at B](../../midpoint/README.md)
without synchronizing the starts of two runs.

Keep the third and fourth timing proposals in that comparison. On the
four trials A, B and C each take equal steps of duration δ. Each of the
85 readers repeats twelve gaps in P = 12δ. B issues at 1%, 2% and 3%
according to rank after each receipt. In the late alternative only
B’s third issues 6, 30 and 54 on mask 28 move to 51%. Their flights
to U take 8.16% of δ in both proposals. Every internal flight exceeds
8.15% of δ. **The assignments and lower limit are trial hypotheses.**
Allow all other issue and arrival dates to adjust within these constraints.

| Sharp limits in fractions of δ | Early | Late |
|---|---:|---:|
| U’s gap from 25 to 26 on mask 28 | < 0.4809 | < 0.0009 |
| Flight H of B’s operation 5 to Z on mask 19, A and B keeping their relative origin | > 0.4276 | > 0.9076 |
| Same H, allowing origins to reset | > 0.4275 | > 0.4275 |

These are separate extrema. They need not occur on the same assignment.
In particular **U’s gap reaching 3/40000 of its period would exclude
the late setting**. The books supply the two receipts, with no independent
measurement yet of this fraction.

## A reading entirely in U’s units

U’s entries 48 through 52 are receipt 24, an issue to B, receipt 25
from B, receipt 26, then an issue to V. Compare two local spans.

* L runs from U24 to U25. B26 receives the issue at operation 49.
  B sends back after B27. Thus L exceeds B26 to B27.
* S runs from U25 to the issue at operation 52. It lies inside the
  [six-payment comparison](WAITING.md). Thus S plus B25 to B27 takes
  less than A24 to A27.

Whenever A24 to A27 takes at most the sum of B25 to B27 and B26 to
B27, **S is strictly shorter than L**. The proposed clocks meet this
condition with equality. This implication uses only strict order and
the stated comparison. Each span advances by one receipt and one issue.
Any fixed price per receipt and fixed price per issue at U gives the
wrong equality, even with different prices for the two operations.

For the two specific flight settings, L also contains B’s wait and
two flights. It exceeds 1.1931δ early or 1.6731δ late. The upper bounds
on U’s shorter gap in the table hold even for S. Consequently

    (U26 − U25) / (U25 − U24) < S/L < 1603/3977 early or 1/1859 late.

The replay approaches the upper and lower limits together, so both
ratio bounds are sharp. Uniform local receipt counting assigns the first
ratio 1. Uniform local event counting gives 1/2. Neither is a valid
duration assignment under these hypotheses. The ratio can be tested at
U without using A’s unit for the reading.

## Why one test needs no alignment

The [six payments](WAITING.md) starting after A24 leave exactly δ for
all six waits and flights once B25 to B27 is accounted for. U25 to U26
is contained in one of those waits. For the late placement that leaves
less than (1 − 0.51 − 0.0816 − 5 × 0.0815)δ = 0.0009δ. The early
placement frees another 0.48δ.

For the other test use mask 28’s B3 to U1, U2 to V1 and V2 to A3.
Thus A3 − B3 exceeds B’s wait plus (0.0816 + 2 × 0.0815)δ. On mask 19,
the outward payments through Y into Z2 arrive before Z4, which receives
B’s operation 5. Hence A3 − B3 is less than H + (0.01 − 2 × 0.0815)δ.
With the same A3 − B3 in both trials this gives the second row. Separately
on mask 19 the [five-flight comparison](WAITING.md) gives the third.

The [exact replay](offsets.py) checks all 8,436 internal transfers. It
places B’s issues as stated and reserves each other issue a strict interval
after its preceding receipt and before delivery less the flight floor.
Preliminary issues can be placed before the first receipt. For each bound
it constructs a weak solution at the limit and a strict one nearby. Convex
combinations approach the limit from within. The strict solutions may use
different offsets between the two alternatives.

## What a common energy calibration would have to satisfy

Suppose each local sequence is predicted with certainty by its own freely
evolving quantum system. Use a fixed readout for direction and door,
a time-independent Hamiltonian bounded below, no external inputs and
fresh copies at the queried dates. Let Eᵢ be the mean energy above ground
of the entire predictor at reader i. Its elapsed times must use the same
conversion as the flight test. The following readings on mask 28 fix the
distinguishable operations during the six waits.

| Reader | Local operations, inclusive | Distinct answers | Lower bound on Eᵢ times wait divided by h |
|---|---|---:|---:|
| A | 45 to 48 | 4 | > 1 |
| Y | 47 to 48 | 2 | ≥ 1/4 |
| Z | 47 to 50 | 4 | > 1 |
| B | 51 to 54 | 4 | > 1 |
| U | 50 to 52 | 3 | ≥ 1/2 |
| V | 49 to 51 | 3 | ≥ 1/2 |

Use the [four-answer proof and two-answer inequality](../../midpoint/energy/README.md)
on the [recorded operation blocks](energy.py). For three different answers
apply the two-answer inequality to both consecutive pairs. The sum of the
six waits exceeds the sum of these coefficients times h/Eᵢ. Consequently,
even without the flight floor, at least one predictor requires **Eᵢ P/h > 51**
when A24 to A27 takes 3δ and B25 to B27 takes 2δ.

For the late clock with the stated flights the five waits other than B’s
together occupy less than 0.0009δ. Their coefficients sum to 13/4.
At least one of those five predictors therefore requires **Eᵢ P/h > 130000/3**.
This is a conditional energy requirement. A separate energy measurement is
still needed to apply it. The claim concerns predictors of every specified
operation, leaving receipt-only clocks and externally driven predictors open.

Run `python -IBS offsets.py` and `python -IBS energy.py` here.

## Change which receipt brings the news

On the same bounded 202 mask 28, reverse the receiving priority. Keep
rotation one. U’s operation 49 still pays B after U24 and B receives at
26. In the original order B’s return after B27 reaches U25. Now the
neighbouring payments into U arrive in the opposite order and B’s return
reaches **U26**. The complete comparison now reads

    A24 → Y24 → Z24 → B27 → U26 → V26 → A26.

The interval enclosing B26 to B27 now extends from U24 to U26.
Indeed with the changed priority **either gap at U can be longer**.
Take uniform gaps of one at A, B and C, twelve repeating gaps of total
duration twelve at each reader and unrestricted positive flights.
Both (0.1, 1.5) and (1.5, 0.1) work for U’s two gaps. Here only the
order and the uniform and repeating rates are retained. These witnesses
use no prescribed pointer offsets or flight floor.

Run `python -IB priority.py`. This [control](priority.py) follows the
same signed payments on matched A–B, C–B and U–B registrations through both
orders of independent service to settlement. The witnesses check all
85 retained books and all three sets of positive reports on the changed
preparation. U’s latest B marks on its receipts 24 to 26 change from (24,27,27) to
(24,24,27). The original inequality follows the matched return.
A credit number alone would attach it to the wrong event.
