# Two neighbouring clocks on one released probe

Observers 17 and 28 each received the same released unit three times. After their first four readings, a proposed calibration made a definite forecast. If a tick at each station adds a fixed positive amount of one strictly advancing, unwrapped probe phase, then 28 must see its third receipt first. **17 saw it first and paid the probe directly to 28.** Each station was free to choose its own zero and scale.

This is a control for the use of raw detector ticks in an OW-03 material-clock measurement and its proposed energy and dispersion applications in OW-02 and OW-30. The six readings are native. A physical measurement of carried phase, independent energy and wavelength is still needed.

## What the neighbours recorded

Use the [bounded Level 202 preparation](../../observer_trials/README.md#a-return-to-observer-0), seed 1499 and grant 15. On a cleared patch, observer 0 released one unit. Follow each uniquely available unit to the payee using the payer's original door and ordinal, matching mask and the receiver's corresponding original. Number the legs from 0's issue at receipt count 1953, starting with leg 1. The reserve at 19 can first be admitted after leg 1,976. The isolated and reserve acquisitions have identical original books through that trigger. All six readings below precede it.

| Receipt | Observer | Observer's receipt count | Own entry | Working ticket (payer, door, ordinal) | Matched leg |
| --- | --- | ---: | ---: | --- | ---: |
| A₁ | 17 | 1898 | 3798 | (32, 1, 634) | 561 |
| B₁ | 28 | 1861 | 3724 | (15, 0, 623) | 600 |
| B₂ | 28 | 1862 | 3726 | (49, 2, 605) | 602 |
| A₂ | 17 | 1899 | 3800 | (28, 1, 622) | 603 |
| A₃ | 17 | 1900 | 3802 | (6, 1, 644) | 605 |
| B₃ | 28 | 1863 | 3728 | (17, 0, 635) | 606 |

The paid path establishes the order. Its number of legs is an index only. Each observer's clock here counts its own receipts. Selection was retrospective. Among the 45 neighbouring pairs with an entire tick of each enclosed in a tick of the other on this common prefix, (17, 28) is the lexicographically first. The forecast below uses the first four readings after that retrospective selection. Release 32 supplies a repeat on a different isolated flight.

## What four receipts predict

Suppose a single scalar phase can be compared across the path, with values $A_i$ and $B_i$ at the respective receipts. Fixed amounts per tick would give $A_3=2A_2-A_1$ and $B_3=2B_2-B_1$. Their difference would then be

$$
A_3-B_3=2(A_2-B_2)+(B_1-A_1)>0.
$$

Both terms on the right are positive from the first four receipts if phase increases strictly. This forecasts the order $B_3,A_3$. The two actual receipts give $A_3,B_3$. Four phase coordinates 0, 1, 3, 4 assigned in receipt order illustrate a valid calibration before that comparison. They predict 5 for the next receipt at 28 and 8 at 17.

**A third station measures how much the rates would have to vary.** Permit zero phase advance on any hop and variable tick advances at 17 and 28. Write $a_i=A_{i+1}-A_i$ and $b_i=B_{i+1}-B_i$. Reordering terms gives an exact identity,

$$
(a_1-a_2)+(b_2-b_1)=(B_1-A_1)+2(A_2-B_2)+(B_3-A_3).
$$

During the first gap on the right, the same packet visited station 72 on its own receipt counts 1740, 1741 and 1742 at legs 566, 584 and 586. Let $D$ be the phase advance from its first to third reading. For any nondecreasing phase, the right side is at least $D$. Thus **at least one of $a_1-a_2$ and $b_2-b_1$ must be at least $D/2$.** This implication needs neither distances nor minimum transit times. It gives a prospective quantitative test for an independent phase detector at 72. The books supply two local ticks there. They do not supply $D$ in radians.

With only weak monotonicity and fixed rates at 17 and 28, the three ordered gaps on the right must all have zero advance. The assignment 0, 0, 1, 1, 2, 2 to the six visits exhibits this possibility. It requires complete phase stasis through the three visits at 72. A modulo-only detector without an independent cycle count also leaves the unwrapped phase undetermined.

## Can station 72 keep the missing cycle tally?

We compared its three receipts with its own three outgoing tickets, then repeated the same released flight with a locally funded reference at 72. In the reference arm both later clock counts, 1741 and 1742, were still recorded. The added reference made both visits. The original reached collection without returning. Matching the tickets backwards verifies the change of identity. [Local turn test, control and native replay](TURN.md) · [Five replay frames](turn-replay.json)

## Controls and scope

- **Same neighbours, different isolated release.** On release 12 they record the sequence 28, 28, 17, 28, 17. Two fixed per-station affine readings 0, 2, 3, 4, 5 respect every comparison. The test can admit a fixed calibration.
- **Repetition.** In isolated release 32, 17 records 1909, 1910, 1911 and 28 records 1870, 1871, 1872 in the same order as the six-row table. This repeat uses the isolated acquisition throughout. Its final receipt at 28 lies beyond the point where the separate reserve experiment could add another unit.
- **Physical interpretation.** The exclusion applies to two fixed detector-credit conversions to one advancing scalar. A clock carried by an excitation can advance by unequal amounts between detector visits. Observer motion, differing proper times, and a phase that stays constant on some segments remain possible. The existing [two compatible geometries](../../observer_trials/data/metric.json) assume a proper-time increment for a station's tick along its own history. A common affine phase along the probe would be a further assumption. Neither a rest mass nor a frequency follows from these raw counts. A decisive next comparison would read phase by an independent instrument on the same releases, preserve the cycle count and compare with a separately measured rest-energy anchor.

Rebuild with Python 3, using only the two original [observer archives](../../observer_trials/data/inventory.json). The script matches all 32 isolated flights and checks the prefix against the independently acquired reserve books. No new native simulation is needed for this reading. [Exact records and controls](readings.json) · [Viewer frames](replay.json) · [Verification program](verify.py)

```sh
python3 -I -B verify.py
```

[Replay this comparison in the Collider](https://ldc.floatingpragma.ai/?view=openwave&experiment=matter-clock)
