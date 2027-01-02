# Which observers can detect when 40 received its grant?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Give 40 the same extra grant at three cuts with identical local entries and clock marks. In two cases it changes the third answer at 23. In the last case it misses that reading. **One unit suffices after end 33 in the five delayed preparations.** Without the earlier grant, two are needed. Both thresholds and the timing controls agree with the [published predictions](LOCAL_PROBE_PLAN.md).

[Native branches](local_probe.json.gz) · [Acquisition](acquire_local_probe.py) · [Replay](local_probe.py) · [Support of the original answers](LOCAL_PAST.md)

## The test at 23

Use command one, zero shift and route, thresholds 113 and 118. After first clearance fund 21 and 38 together with 40 or 60 units each. O uses just that purchase. X adds a simultaneous unit at 10. E, M and L give a unit to 40 after 25 or 26, 27 or 28, and 29 half-services respectively. Test both receipt priorities and both worker traversals.

Count [completed updates](COMMITTED.md#which-stops-are-local) at 23. At four consecutive ends beginning at $c$ read its previous and current signed entries and the counts it knows for 19 and 40, in that order. A positive entry is a receipt, a negative entry an issue. Give 40 zero, one or two additional units immediately after end $c$. The minimum that changes an answer is $q$.

| $c$ | Trial | $q$ | Counts at 23 before the grant | Counts at 23 two ends later at threshold | Signed pair three ends later at threshold |
|---|---|---:|---|---|---|
| 21 | O, X | 2 | $(123,126)$ | $(123,127)$ | $(-40,-10)$ |
| 33 | O | 2 | $(126,129)$ | $(126,130)$ | $(-38,-40)$ |
| 33 | E, M | 1 | $(126,128)$ | $(126,130)$ | $(-38,-40)$ |
| 33 | L | 1 | $(126,129)$ | $(126,130)$ | $(-38,-40)$ |

The first two answers agree with the reference. At or above threshold the arrival from 40 joins the arrival from 38 at end $c+2$. Observer 23 reads $(38,40)$ in ordinary priority or $(40,38)$ in reversed priority. The counts persist at the fourth reading. The payment back to 40 then gives it receipt 6 with mark 123 in the first row or receipt 9 with mark 126 in the other rows. In particular **the receipt clock at 40 stays fixed through the changed answer**.

Below threshold all four readings at 23 agree with the reference. They also agree when three units each go to 21 and 38 instead, or to all of 19, 8, 21 and 38. These controls test [the local service argument](LOCAL_PAST.md#which-interventions-preserve-the-answers) for the three changes only.

## A choice that 40 cannot make from its own book

Give $q$ units to 40 just after end $c$, $c+1$ or $c+2$ at 23. Immediately before admission, 40 has exactly the same signed prefix and the same pair of counts in all three cases. It has 10 entries and counts $(123,127)$ for $c=21$. For $c=33$ it has 16 entries in O or 17 in the delayed trials and counts $(126,130)$.

The first two cuts produce identical eight signed books and endpoint marks through clearance. In the third, all four readings at 23 match the unfunded control for that preparation. The laboratory intervenes at a different point in the service while 40 has no new entry. Its local record cannot select which cut will be used.

## A distinction that survives outside the two endpoint books

This comparison was found by matching the first archive after acquisition. Compare the immediate and last cuts with the same grant $q$.

* At $c=21$, the signed book of 40 differs at posting 11. The first changed mark at 19 occurs on receipt 7, reading 127 or 128 respectively.
* At $c=33$, **all seven signed books apart from 23 and both endpoint mark streams agree through clearance**. The pair at 40 sampled at end 36 of 23 can differ because 40 has reached a different position by that external cut. Comparing the same positions on 40's own book yields identical marks.

In the second comparison the [mark propagation rule](../../../SPEC.md#observer-notebooks-and-agreement) predicts which other observers can tell the difference. On the following completed intakes, read the count of 40. The numbers in brackets are local signed positions, including issues.

| Observer and position | Immediate | Last cut in E, M | Last cut in O, L |
|---|---:|---:|---:|
| 38[80] | 130 | 128 | 129 |
| 21[81] | 130 | 128 | 129 |
| 8[51] | 130 | 128 | 129 |

The distinguishing count reaches 38 from 23, then 21 from 38 and 8 from 21. At 38 the payment arrives at posting 80 under ordinary priority and 79 under reversed priority. Both intakes end at 80. Both counts at 3 and 10 agree at every completed intake through clearance.

**A second native measurement.** We recorded those predictions before a [fresh capture](acquire_local_probe_marks.py) at 40 units per donor. It reads the [committed pairs](local_probe_marks.json.gz) at 38, 21, 8, 3 and 10 after every intake through clearance, for the two cuts in each of the six preparations under both priorities. Each of these 24 branches agrees under both worker traversals. The table gives the **first** distinguishing intake at each reader. The two negative controls at 3 and 10 also hold. At 60 units the corresponding comparisons are reconstructions from the first archive alone.

## Replay and scope

Run `python3 -IBS local_probe.py` here. It checks all 224 branches of the first archive, the [original](extra_ten.json.gz) and [delayed](external.json.gz) references, the service recurrence and both sets of native readings against the matched payments. With native dependencies, `python3 -B acquire_local_probe.py` and `python3 -B acquire_local_probe_marks.py` repeat the two acquisitions. They test both traversals and retain one copy of each agreed result. No new signal format or service rule is used.

The two end observers can miss the distinction that an interior reader records. An account of the [local detector](INTERVAL_ACTION.md#the-action-paid-by-the-detector) must include any control selecting that distinction. These tests give no elapsed duration for the intervention and no assurance that its power or controller lies within a weighed region. Inferring gravity from the readings requires that independent physical comparison.
