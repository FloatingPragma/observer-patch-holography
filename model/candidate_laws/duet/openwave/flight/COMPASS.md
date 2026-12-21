# Predicting a payment from a map of shared answers

**Five meetings led to a one-unit face payment and 44 to none.**
A map recovered from earlier payments, the two meeting names and the
meeting refund give all 49 outcomes on [stable approaches](RECORDS.md).

[Reader](compass.py) · [Names and comparisons](compass.json) ·
[Finite prediction](TRIGGER.md) · [Original flights](FREE.md)

## 2b · Recover contacts

Take the [archived launches](launch.py) from 0 and 13 in file order.
At each productive face comparison keep the five home names on
the ready answers. Drop order, face number, recipient and repeated
sets. The twelfth distinct set first appears at payment 38 in
flight 8, counting flights from zero. File order defines a sample,
with no implication for elapsed time.

Use Duet's L0 surface premise. There are twelve pentagons, every
contact belongs to two and distinct pentagons can share at most a
vertex or an edge. Consequently two names are neighbours precisely
when they occur together in two distinct sets. Sixty pairs occur
once and thirty twice. The resulting three contacts at each home
give layers of sizes 1, 3, 6, 6, 3, 1 by shortest contact count from
0. The unique farthest home is 13. This supplies a graph distance.
Physical ranges and a spatial metric remain open.

## 2a · Apply the map

Exclude flights 0 through 8 in full. Keep only the 49 remaining
flights with every face stable on the causal past of the strict
meeting. This eligibility check uses the [full earlier joint
records](RECORDS.md), which the two meeting homes alone may lack.

Read the meeting homes and the change $R$ in their combined reserve
in whole units. By the [stable meeting census](TRIGGER.md), a blank
contact gives $R=1$ and a written one $R=3$. Predict one later unit
exactly when $R=1$ and both homes have equal distance from 0.
The possible winning groups are precisely the two lists containing
both names. Any of the eight homes in their union can receive it.

| Meeting | Flights paying | Possible groups | Actual recipient at own ready count |
| --- | --- | --- | --- |
| 7–16 | 21, 33, 45 | 0 4 6 7 16 or 7 11 12 16 17 | 12 at 52, 16 at 44, 4 at 99 |
| 9–19 | 101, 111 | 1 2 5 9 19 or 9 13 14 18 19 | 13 at 53, 19 at 208 |

The reader checks both eligible groups against the enabled payments
after each meeting and checks the actual winner, payee and tick.
The winning group shares the meeting homes, so its payment is later
on both lists. No group, payee or deadline is singled out in advance.

The refund alone gives 25 false positives and equal distance alone
gives three. Recentring the same map at any home other than 0 or 13
makes 3 to 16 errors. The two launch homes give identical predictions
since their distances to each home sum to five. This control varies
the assumed origin on fixed records. [Changing the opening](TRIGGER.md#a-closer-source-changes-the-prediction)
tests a different physical preparation.

Only the map excludes the test flights. The payment outcomes were
already known and the rule follows from a separate finite enumeration.
This retrospective comparison checks the map's use in predicting
release of stored work. It establishes neither radiation nor a speed.

## Reproduce

The receipt stores the distinct groups and one row per test flight
with flight number, two names and refund, followed when paid by
the winning group, recipient, tick and credit. The default check
rebuilds the graph and checks these records against the journals.
Add `--replay` to recover the names again from native answers on
the nine survey and 49 test flights with their original seeds.

~~~sh
python -B -m model.candidate_laws.duet.openwave.flight.compass
~~~
