# Does the load stay at its first destination?

**Two ordinary 1,280-home histories distinguish joint from
additive steering on the first transfer. Neither distinguishes
them on continuous retention at the first destination alone.**
A change of receiver after the first transfer erases much of
the distinction in this coarser reading. The same comparison
reveals a common threshold in the order of the contacts.

[Plan](STAY_PLAN.md) · [New receipt](stay_receipt.json)
· [First movements](repeat_launch.json) · [Retention](stay.json)
· [Where the information goes](coarse.json) · [Replay](REPLAY.md)

## 1 · One more whole sphere

L3-1973001 ran from random initialization to consent after
652 active writes. Receivers 0 and 1279 agree on the active
reports and seal on 700 and 696. Both complete service orders
give the same commitments. Each origin counts $\pi/(6\ln 3)$
per active interval. The [first departure test](LAUNCH.md)
keeps closes 1–63. Two decoders first disagree beyond
$10^{-7}$ at close 64. The latest scored outcomes have label 64.
The reports are available for comparison at seal. The other
four histories are retrospective controls.

On this fresh delivery 161,784 loop readings give a log
ratio of 27,705.87 favouring joint over additive propagation.
Of 602 isolated opportunities, 395 start on doubles and 207 on
vacancies. There are 74 misses. No eligible origin is home 0.
Against additive steering, first movements give **10.84**
natural log units, above the planned 8.0064. The descriptive
contributions are +4.19 for doubles and +6.65 for vacancies.
The comparisons against sign averaging and uniform directions
give 5.78 and 5.79. Neither reaches the threshold this time.
The added log odds for the higher measured loop cost lie
in [−0.317, 0.571] at the same likelihood cutoff.

## 2a · A prediction through the receiver's close

For an isolated home A and a prospective first destination B,
let z be the measured outward closing value signed by the
load at A. [Thread inherits](../../unison_shuttle/law.py)
priority $z-b$ for this contact, with $b=1/2$. B's two other
neighbours started single, as did B. Their contact priorities
are zero. Changing b does not affect the order of A's three
trials. It does affect the order at B.

* If $z<b$, B has already held both other contacts when
  the load arrives. It keeps the load until its close.
* If $z>b$, B receives first. Until B sends the load on,
  neither incoming partner can carry a foreign deviation.
  Otherwise the [isolation test](../first_move/README.md)
  would have marked B with that origin through the same
  ordered single contacts. B must keep the load in two
  independent fair comparisons. The probability is 1/4.

Count B as holding only if no subsequent contact there changes
the load before close, even if a later return is possible.
All 1,596 first arrivals on the five histories were checked
through the first subsequent change or close. The [tests](test_stay.py)
verify this with the other endpoint of each contact and confirm
that different eligible origins never share deciding edges at
a close. L2 and L3 exposures are kept separate.

### Hide the closing meters

Use the [first transfer integral](LAUNCH.md) for each destination.
Multiply its integrand by 1 below the threshold on the signed
meter and 1/4 above. Split the integral at the threshold. The
fourth outcome combines misses and arrivals that fail to stay.
A fixed quadrature and an adaptive integral agree to $10^{-10}$.
The discarded Gaussian probability beyond ten standard deviations
is below $2\times10^{-23}$.

| Start | Trials | First moves | Held | Predicted held | Log ratio vs addition | vs b = 0 | vs b = 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1962001 | 171 | 152 | 81 | 79.4 | 0.53 | 1.98 | 1.42 |
| 1962002 | 218 | 189 | 90 | 100.9 | 0.33 | −0.66 | 5.18 |
| 1962003 | 186 | 168 | 91 | 85.8 | 0.13 | 2.91 | 0.73 |
| 1963001 | 631 | 559 | 295 | 291.7 | 0.45 | 6.43 | 6.09 |
| **1973001** | **602** | **528** | **297** | **279.5** | **0.69** | **10.05** | **1.83** |

Addition keeps the same threshold. The other two alternatives
keep the joint field. Each comparison specifies the same
conditional distribution up to the proposed change at the
observed opportunities. None is a new repair history.
Only the zero threshold loses decisively on the fresh start.
The [bounded likelihood argument](LAUNCH.md#why-a-stopped-history-can-be-scored)
uses at most 20 directed comparisons on the fresh start,
each at 1/3000. The ratio for first departure and that for
retention use overlapping data.

### Disclose the sender's meter and its first transfer

Predict whether B will keep the arriving load, withholding
B's contact order and later words. On 1973001 all **212 of
212** below 1/2 stay. Above 1/2, **85 of 316** stay against
79 expected. A threshold of zero assigns probability 1/4
instead of one to 57 observed retentions, giving $57\ln4$
or 79.02 log units. A threshold of one assigns probability
zero to 49 observed departures.

Finally disclose B's order for **every** prospective
destination, including those that received nothing. Each last
slot gives a lower bound on the threshold and each first slot
an upper bound. There are no middle slots. The data bracket
the threshold as follows, allowing endpoint ties.

| Fresh start | Largest signed meter with last slot | Smallest with first slot |
|---|---:|---:|
| Doubles | 0.49824064 | 0.50040579 |
| Vacancies | 0.49584672 | 0.50120043 |

The common interval contains 1/2. For unit charge q and
outward reading C, the decrease in the quadratic cost
$C^2/2$ on changing C to $C-q$ is exactly $qC-1/2$.
This explains the supplied priority coefficient in those
units. The law already sets it. The bracket checks its
observability and supplies no independent force scale.

## 2b · What information does the observer lose?

A [follow-up calculation](coarse.py) keeps seven alternatives,
a miss or each destination with and without retention.
Summing over the retention flags gives the first transfer test.
Combining all departures after receipt with misses gives the
held test. For joint versus additive propagation, sum
$\sum_i p_i\log(p_i/q_i)$ at the attained opportunities.
This gives the expected discrimination available to each
reading under the joint predictor.

| Start | First destination | Held destination only | Both pieces of information |
|---|---:|---:|---:|
| 1963001 | 13.47 | 0.26 | 29.49 |
| 1973001 | 11.65 | 0.24 | 25.26 |

High priority favours an early arrival and leaves two chances
to leave again. The held test loses over 98% of the joint
information in these histories. A weak comparison at close
is therefore compatible with a strong effect on ordered
transfers. The seven-outcome calculation is descriptive.
No further independent trial was run for it.

This is one prediction through the recipient's own close.
A load may have moved through several homes by then. The
experiment leaves its final location after onward transmission,
its persistence across intervals, an independent distance and
its inertial response open. A gravity argument still needs the
same source to predict calibrated clock and motion readings.
