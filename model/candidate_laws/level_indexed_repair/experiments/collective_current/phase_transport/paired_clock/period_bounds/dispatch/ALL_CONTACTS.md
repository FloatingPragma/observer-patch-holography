# How much time could all the payments spend in flight?

**2b · Conditional timing test.** Use [the four train trials](../README.md)
on bounded Level 202. Extend [the three-link test](FLIGHT.md) to all 8,436
internal dispatches matched to receipts in the 85 books. Suppose each
dispatch arrives exactly d later on a proposed dating of those events.
Retain strict local word order, including issues. Give every reader a
twelve-gap period P, with B and C uniform. Vary [A’s three gaps](../../return_phase/SPACING.md)
starting at its first receipt.

| Repeated gaps at A in units P/24 | Possible flight duration |
|---|---|
| 2, 2, 2 or 1, 1, 4 | 0 < d < P/72 |
| 1, 4, 1 or 4, 1, 1 | 0 < d < P/96 |

Even knowing d = P/120 would leave all four readings of A’s clock possible.
An independent lower bound of P/96 would exclude the second row under these
hypotheses. The books alone supply neither identical flights nor a duration
in physical units.

## Why these open intervals are exact

For each internal issue substitute its matched receipt date minus d.
Two consecutive such issues then compare their receipt dates directly.
An issue after a local receipt places its destination more than d later.
Reading the resulting strict comparisons along three paths on mask 19 gives

    A6 + 3d < B7,      B9 + 3d < A9,      A3 + 4d < A4.

The first two imply 6d < (A9 − A6) − (B9 − B7) = P/4 − P/6.
The last gives the tighter bound when A4 − A3 = P/24. These paths compare
dates. They need no claim that one physical signal traversed each path.

Run `python -IBS all_contacts.py`. The [integer check](all_contacts.py)
verifies the individual comparisons and [constructs dates](flight.py) at
both endpoints with weak inequalities and at P/120 with strict inequalities.
It keeps even A, B and C’s respective origins fixed across the four trials
and checks the reported stamps. Interpolating each endpoint with a positive
share of the strict assignment gives every interior duration. Issues to the
unobserved exterior fit in order between adjacent dated events. Flights
through that exterior remain outside this test.
