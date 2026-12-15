# Can two gaps widen while the supplier ends where it started?

**Yes on N. On P it depends on the final charge order.** With both gaps at
least two places wide, the sharp minimum net payment from an N launch
price of 12 is four rungs. N can also start and finish at 16. From the
least P price with the three ordered tags, the supplier must **gain**
at least six rungs. Both limits occur on the same 26-record flight.
Moving the negative P group to the middle permits a zero balance.

[Predictions](idle_gap.json) · [Calculation](idle_gap.py) · [Independent replay](test_idle_gap.py)

## 2a · Same preparations, one measurement before release

Keep the [unmeasured flight's guide](packed_colour.md), parked companion
1557807087, faces and fixed exterior. Level 202 radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are simulated follow-ups. Supply either [low pair](free_pair_gap.md)
on 446…455, including mixtures and coherent sums. The receipt lists
the holders at both ends of the experiment.

Read the price of G **before** switching to A. Include this switch in
the bill. G has no active exchange near the launch. This differs from
[beginning at A](first_credit.md), whose price includes two active turns.
Read the ordered nine stocks in three groups of three, skipping vacancies.
Require two positives per group, three even positive-pair signs and
charges in thirds (−1,2,−1) N or (2,2,−1) P. Use a joint projector
preserving all alternatives within the specified answer, including
locations. Every selected starting layout has both groups of neighbours
touching at the two dividing cuts.

Run 26 continuing records from A, counting waits and retaining every
electric phase and contact. No intermediate answers. At E26 require
occupied triples 443–445, 448–450 and 453–455 and repeat both the tag
and price tests. Change only the **terminal** P order in the control.
Count misses at either end as zero. The rates are joint probabilities
per original attempt.

| Charges | Initial price | Terminal price | Net supplier loss | Joint rate above |
|---|---:|---:|---:|---:|
| N | 12 | 16 | 4 | 1.8 × 10⁻¹⁰ |
| N | 16 | 16 | 0 | 6.9 × 10⁻¹⁰ |
| P | 30 | 24 | −6 | 4.2 × 10⁻¹¹ |
| P ending (2,−1,2) | 30 | 30 | 0 | 9 × 10⁻¹¹ on line one |

The first three bounds hold across the corresponding low pair. The
last control has only one final stock order and one allowed singlet
colour vector. The nonzero transition is a row on the two incoming
lines. One coherent combination therefore misses it exactly.

## 1 · Bounds independent of age, shape and phase

One rung is 1/108 radian per continuing record. Write R for the sum
of squared cut readings after subtracting the same 444-link prefix
(0 on N, 444 × 9 on P) and common parked terms. Let L be the total
vacancies between ranks 3 and 4 and between ranks 6 and 7. Then

* **N in any order** satisfies R ≥ 12 + L.
* **P in order (2,2,−1)** satisfies R ≤ 56 − 8L.

Pack the nine against the right wall. For each order of the group
charges there are 27 choices of the weak positions. Put Q equal to total
charge in thirds and eⱼ equal to −Q plus the first j charges.
The packed reading is \(3Q^2+\sum_{j=1}^8 e_j^2\). This gives minimum
12 on N and maximum 56 on the stated P order by direct enumeration.
Each vacancy moved from the left prefix to after rank j adds exactly
\(e_j^2-Q^2\), including j=9 at the right wall. On N the two gap
coefficients are at least one and all others nonnegative. On ordered P
all fields have magnitude at most three and both gap coefficients are
−8. The [integer checks](test_idle_gap.py) exhaust these coefficients.
Because R and the gap and charge reports are diagonal, the inequalities
hold for each joint outcome with arbitrary interference.

Thus two gaps of at least two require R ≥ 16 N or R ≤ 24 ordered P.
Conversely at unchanged price 12 on N **neither gap can open**, and at
unchanged price 30 on ordered P the total width is at most three.
The bounds concern joint reports. Whether the free motion preserves
the groups remains open. With the charged P prefix, shortening the field of
magnitude three releases work. The P bound fails when the order changes.

## 2a · Does this measure switch work?

At the two specified stops the active generator on the reachable
layouts is exactly electric. With a sharp initial answer the
[conserving supplier](spread_bank.md#how-the-instrument-pays) therefore
ends at its starting level plus initial minus final R on each accepted
trial. Its intermediate levels are unobserved, so within the initial
price sector the material amplitudes at a fixed terminal R add
coherently. Use the [same finite guard and phase compensation](wider_gaps.md)
including the first switch. A 2,400 rung guard in each direction covers
17 cuts of magnitude at most six and nine active pairs. The prefix
subtraction for the electronics may start at 438, adding an equal
constant at both ends. Elsewhere the all-age inequalities refer to
electric readings. Active exchanges can cost extra. No bank is assumed
for an unlimited flight.

The calculation propagates each accepted starting order coherently in
the five-dimensional singlet basis, retaining only layouts that can
reach the terminal report. Tests also propagate the projected pair on
the full local word arrays. The receipt uses four input probabilities
at scale 10¹⁸. Allow 10⁻¹⁴ absolute numerical error per joint
probability, hence 4 × 10⁻¹⁴ on its two-line minimum. The transfer norm
from the entire accepted singlet input sector for each row is below
.0014 allowing 10⁻¹⁰ numerical error. Subtract .0014 × 10⁻⁵ from the
resulting amplitude lower bound for the [launch uncertainty](free_pair_gap.md#numerical-scope)
within that singlet support before squaring. No sampling precision at
these rare rates is claimed.

This prices a specific opening, including the changes of active contacts.
The start test changes the unmeasured preparation. There is no assertion
of tag continuity between endpoints, of small peak borrowing, of
confinement within each group or of lasting escape. Preparation costs,
exterior work and apparatus reset still obstruct a rest-energy comparison.
The result does not extend the [OW-04 scope](../row_04/SCOPE.md) to a
persistent baryon or establish the mass ordering or absolute masses.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.idle_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_idle_gap"
~~~
