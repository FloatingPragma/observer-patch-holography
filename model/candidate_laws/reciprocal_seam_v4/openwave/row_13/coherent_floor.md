# Can coherence across a gap hide a cheaper intact preparation?

**The price cannot fall below the established separated floor on
either inventory.** This first comparison proves the N bound. The
[distance-dependent correction](release_gap.md#1--closing-the-remaining-p-correction-for-the-tagged-preparations)
supersedes the .000202 slack below on P. The [closest trials](separated_limit.md)
place the unknown separated minima within .000042 of the two lower limits.
All bounds preserve interference between outcomes.

[Certificate](coherent_floor.json) · [Integer calculation](coherent_floor.py) ·
[Direct neighbour checks](test_coherent_floor.py) ·
[Sharp comparisons](electric_contact.md)

## 2a · Three possible answers

Use the same Level 202 radius 7,904 [guide](neutral_reach.md), release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
These are calculated follow-ups. Park 1557807087 with the upper on N or
the lower on P. Number the remaining path from 1557807085 to 1557806862
as 0…455. Retain the fixed exterior and reciprocal writes. Use the
[specified inventories, alternating triple tests and endpoint guards](electric_contact.md)
with certainty. This still allows arbitrary correlations, upper positions
and phases. Count continuing local records including waits.

At any chosen stop compare the field immediately beyond the fourth charge
on N or third on P. At this cut score three mutually exclusive answers.

* **p** is the probability of nonzero field.
* **t** is the probability of zero field with the next charge adjacent.
* **s** is the probability of zero field with a neutral place between.
  Thus s=1−p−t. An upper counts as neutral.

On independent matched copies at the same stop read h, the mean price
in radians per continuing record after a uniform switch to A…G, without
a further visit. Exclude only the parked link. Record every attempt.
The uniform survey gives electric squares divided by 108 and exchange
coefficient γ=π/28. No layout is copied before measuring h. The bounds are

    N     h ≥ .376588 + .010 t + .102412 p
    P     h ≥ .593614 + .005 t + .052386 p.

For N even reaching the [first separated trial ceiling](shape_floor.md)
h<.379430 requires s>.7158. On P this calculation leaves a possible
interval below .593816. The [stronger proof](release_gap.md) excludes
that entire interval. Use its updated base price and the upper
calibration limit H on h in s≥1−(H−base)/coefficient of t. The
[trial comparison](separated_limit.md#how-much-touching-can-hide)
reports the resulting precision requirements.

## 1 · Keep exchanges between the answers

First reduce γ to g=.112199 in the entire positive exchange form.
Use norms of the amplitudes at each charged layout as in the
[quartet proof](shape_floor.md). On the zero-field layouts the two
screened groups touch or have a gap. Keep the whole squared difference
for every hop that opens or closes a gap.

At contact allocate g/3 to each positive facing the other group.
Two positives pay 2g/3 by the two alternating triples. Two lowers
require no allocation. Only a positive against a lower can exchange
between zero and nonzero field. For amplitudes of norms a on the
screened side and b on the other side use

    g(a−b)² ≥ g a²/3 − g b²/2.

The remainder is g(2a−3b)²/6. Equal positive amplitudes could pay
zero, so counting a forbidden hop on both sides would be wrong here.

For the nonzero-field layouts use the [charge-word blocks](electric_contact.md)
restricted to those layouts. Every transition across the restriction
previously contributed g to the diagonal. Replace that g by −g/2 as
above. All other retained terms are unchanged. The same positive-vector
check on every block now gives at least .479 N and .646 P times the
nonzero-field probability.

## 1 · The neighbouring group supplies an end

In the screened part, fix the opposite group's charged positions only
as indices of the quadratic form. Bound the price of one group, then
exchange roles and sum. No measurement or pinning of either group
is needed. The neighbouring inner charge stops the group's hops at an
end. The facing positive receives its allocated g/3 at contact.
Every other movement, including a hop away from contact, is retained
in that group's form. The original outer charge guards allow zero
extension. No new wall force is introduced.

**Quartet.** Orient the end on the right by reflection if necessary.
Reflection preserves squared internal cuts by screening. Use the
[8,096 relative shapes](shape_floor.md) with span at most 24. Larger
spans cost at least 25/108 electrically. Discard the squared differences
crossing the truncation. Retain a coordinate d counting intervening
neutral places. At d=0 remove the hop into the end, add g/3 when the
facing charge is positive and **subtract .005** even for a lower.
The matrix after subtraction is bounded below by .188294.

For the integer check use the original positive vector identically at
all d≥8. Compute eight more positive columns for d=0…7. Only motion of
the last charge changes d. Moving right increases the last spacing and
decreases d. At d=8 the new neighbour in column 7 is no larger than the
former one in each relevant entry, so the old inequalities survive.
The test rebuilds every row at d=0…8 using the actual charged positions.
The constant tail needs no limiting approximation. Adding back .005
gives this bonus per touching quartet, twice on N and once on P.

**Left triple on P.** The parked field fixes the electric numerator
5x+3y+z for 1≤x<y<z. If the opposite charge permits z up through
position m, the hop at z=m is missing and the contact term g/3 replaces
it. For 3≤m≤33 the finite row checks give at least .405320. For m≥34
the [previous truncation](electric_contact.md) already gives .405522
because the omitted crossing or actual contact term is nonnegative.
This conditional bound is where the .000202 uncertainty relative to
the earlier P floor enters. Summing gives the displayed inequalities.

## What this decides

The lower readings remain restrictive even with arbitrary coherence
between touching and separated outcomes. They constrain a proposed
binding interpretation of **one** duration survey. They cannot decide
a gain below the resolution of the separated brackets, apply without
the two colour tests and outer guards, or establish survival of an
energy under a sequence of switches. They identify neither the source
of a rest mass nor an absolute energy scale.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.coherent_floor"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_coherent_floor"
~~~
