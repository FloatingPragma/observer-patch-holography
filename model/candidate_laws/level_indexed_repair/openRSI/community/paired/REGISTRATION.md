# Dating the final circuit without a grant counter

**2a and 2b · [Exact reader](registration.py) · [Ordered comparisons](../../../experiments/tidal_shape/reply_area/three/closure/HISTORY.md) · [Why the trips are separate](INLETS.md#why-the-trips-are-separate)**

The worker on the feeder nearest A keeps one bit per payment to A. Does A reply before that worker next pays A, or before settlement for the final payment? At settlement take the **last 285 bits**. Ask two exterior observers for the numbered door of their last payment. These three books suffice to reconstruct all twelve reports immediately before every one of the last 865 entrances, in order. No one sends an absolute grant number.

| Chart | Feeder observer at 12 | A at 1 | Final reports by position | Reporting observers |
|---|---:|---:|---|---|
| Level 2 | 60 | 37 | 5 and 10 | 100 and 64 |
| Bounded Level 202 | 42 | 25 | 4 and 11 | 44 and 48 |

This is a retrospective prediction of records held back at settlement. It uses the known door chart and a final interval of at least 865 separated trips from A’s inlet with rooted doors, one resident per worker and no other inputs. Settlement identifies the shared end. The bits include silence within an interval on 12’s book. A clock comparison in seconds would require more information.

## Predicting the dates

For each of the [108,990 rooted lists](README.md) take the preceding 865 trips around its cycle. A trip ends at 12 or at another outlet. With separation, exactly the first kind gives a reply on 12’s book. Keep the final two reports and the suffix of this binary word. The reader makes the dictionary before examining any held-out journal.

* The two reports in the table with 285 bits give 108,990 distinct inputs per chart. With 284 bits at least two lists coincide in the input.
* These are the only successful pairs among positions 4, 5, 7, 9, 10 and 11, even given every bit of the period. Older bits repeat on the cyclic domain.
* Asking all six observers for final reports reduces the sharp suffix lengths to 244 on Level 2 and 256 on bounded 202.

The uniqueness claim concerns the whole twelve-door list. Any collision there gives different ordered histories, because every cycle returns after 865 trips. From the identified final doors advance 865 times. The successive pre-entrance lists reproduce the preceding period. This gives the exterior histories used in the shorter [31- and 32-comparison test](../../../experiments/tidal_shape/reply_area/three/closure/HISTORY.md) as well as its targets. The two instruments count different events.

## Check against the books

Run `python3 -IBS registration.py`. In each of four [moved releases](../../../experiments/tidal_shape/reply_area/three/TRANSFER.md) and 56 [phase controls](../../../experiments/tidal_shape/reply_area/three/PHASES.md) with seed 1477, read the three specified books first. Match each reconstructed report against the joined receipts and issues only after prediction. All **51,900 entrance dates** agree on every door.

For a feeder of length four funded only at its tip, the [separation proof](INLETS.md#why-the-trips-are-separate) applies from the first payment. The phase controls carry extra initial credit at 7. Here we use the [measured clearance after 512 entrances](../../../experiments/tidal_shape/reply_area/three/phases.py), checked by [service replay](../../../experiments/tidal_shape/reply_area/three/read.py). The reader verifies rooted doors and the signed trip sequence in the suffix. On a shorter feeder, serially compatible books alone can miss overlap. The bit test presupposes the identified inlet. Its sampling still gives the [short-cycle discrepancy](LOCAL_RULE.md).
