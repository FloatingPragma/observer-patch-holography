# Polarization from free releases

The [controlled timing inverse](PAYMENT_READER.md) has a large error
gain. Do the unscheduled releases already resolve the same moments?
The individual fits predict later outcomes. The unrestricted pair fit
does worse than multiplying the single predictions.

## 1 · Matched records

Use the [first 144 releases](REGISTRATION.md) for estimation and the
[later 192](CONJUGATES.md) for comparison. These previously studied
archives start opposite signs at 0 and 13 with reserve 8.5 everywhere,
blank edges and ordinary offers. Each holder follows its own ready marks
to departure or meeting. Match the incoming signs to their opposite
terminal detectors. Read tag 4 as +1 and every other tag as −1. This is
a retrospective split. No new terminal outcomes were collected.

## 2a · Fit and comparison

[The calculation](free_inputs.py) checks the archive digests. It uses
[calibrated axes](INCIDENCES.md) and the approved turns, including the
strict setting. The [upper route law](DIRECTIONS.md) makes these prefixes
independent of the carried polarizations. The tag axis pulled back through
each word gives rows $a^T,b^T$. Fit the two means and the pair matrix
separately by least squares using the two signed observations and their
product. The product has design row $(a\otimes b)^T$. Only after fitting,
compare with the supplied $e_4,e_4$ inputs, both along negative z.

| Earlier design | Minimum singular value | Largest simultaneous 95% half-width |
|---|---:|---:|
| First sign | 6.624 | .533 |
| Second sign | 6.576 | .542 |
| Pair | 3.322 | 1.00 |

For independent releases conditional on the prefixes, a row $L_i$ of
the corresponding inverse gives half-width
$\sqrt{2\log(30/.05)}\|L_i\|_2$ by bounded differences and a union over
15 entries. No independence of the three scores on one release is needed.
The largest observed moment error is .5053. The linear fit even predicts
contrasts of magnitude 1.30, outside the physical range.

| Mean squared error on 192 later releases | First | Second | Product |
|---|---:|---:|---:|
| Earlier mean only | .968943 | .886188 | .979167 |
| Unrestricted linear | .699966 | .622139 | 1.038544 |
| Each fitted mean projected into the unit ball, then multiplied | .699966 | .622052 | .917519 |
| Supplied opening | .695806 | .614302 | .919962 |

The comparison gives no evidence for a correlated source. Rank alone
would have missed the loss of predictive accuracy.

## 2b · A prediction with both tags hidden

On the later 192 prefixes, stop before seeing the terminal answers.
For repeated preparations with the same registered turns, replace the
two tags by [price-corrected clock decisions](AFTER_PAIR.md) at the
respective endpoints, each through 12,288 of its own ready replies.
Use every refusal in the exposure. Do not condition on subsequent receipts.

An exact sector label $D\in\{0,1\}$ gives a score $4D-3$ whose conditional
mean is the terminal tag contrast. The product of scores lies in $[-3,9]$.
Doubling the clock duration squares the exponential error bound, giving
$\delta<.000389^2$ per endpoint. The changes in the expected single
and product scores are at most $4\delta$ and $24\delta$ respectively.
Propagating through the later designs gives less than $10^{-5}$ bias
per recovered moment. This bounds classification bias only. It leaves
sampling noise and calibration error. The archive supplies no such late
clock sample. Matching the same contact words supplies no spatial range.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.free_inputs
~~~
