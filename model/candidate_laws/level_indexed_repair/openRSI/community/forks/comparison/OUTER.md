# What can 33 and 38 recover without the direction of a payment?

**2a and 2b · OPH-15 · source calibration for OW-26 and OW-27.**
On [twelve preparations](CROSSED.md) and their mixtures, four measured
branch return rates and **eight unsigned frequencies** recover the
whole distribution of 48 directed reports. This determines the joint
entropy, including its deficit from the [uniform ceiling](TOGETHER.md).
It gives the distribution of a completed trial. The observers still
have to read what happened on any particular trial.

An older preparation A shows why timing within a turn matters. The
same four rates work at A2. On A, even a positive normalized answer
from the eight frequencies gets **every withheld frequency wrong**.
A count on 33's own book detects and corrects the error on the shared
contact. The reports of 38 also correct the entropy calculation.

[Exact replay](outer.py) · [Work trace test](JOINT_GAIN.md) · [Trial records](calls.gz)

## Inputs and forecasts

Use the [settled Level 2 preparation](FRAMES.md#three-readings), seed
1492, with 14 million extra units at 58. Give each completed trial one
vote. Three issues on a worker's own book form a turn. Use payment
ordinals to match the reports. The purchases and cleared trial cuts are
supplied. The counts cover the closed cycles inferred by recurrence.

* Read the fractions of calls returning from 96 and 0 to 33, and from
  35 and 37 to 38. Call these a,b,c,d. Measure them on the respective
  branches before selecting trial ends.
* At each cut mark a contact if either end last paid the other. Use
  the frequencies of marks on those four exterior contacts, and the
  four frequencies for one specified exterior contact on each side
  both being marked. No shared contact enters these eight numbers.
* Reserve the last doors h,k at 33 and 38 and the four exterior
  inward bits i,j,u,v in the same order. This gives the 48 legal cells.
  All 23 other unsigned frequencies, including the shared mark, are
  then testable too.

On D2 the [work matrix](FRAMES.md) misses 24 of 31 unsigned readings.
The inverse below recovers the 48 directed cells, including the 31
departures from uniformity at fixed exterior answers. For instance it
returns 66977/1292065 for all five marked. The checks also pass on
D1, D47, F, A47 and nine of the ten original [calls](CALLS.md)
schedules, including D2. These panels overlap. This is an exact
reconstruction test using archived trials, without statistical sampling.

## Why the eight readings suffice on the specified family

Write p for the product probability of bits i,j at rates a,b and q
for u,v at rates c,d. A pair of bits with given single frequencies
has only one free coefficient. Its probability equals its product law
plus that coefficient times the parity sign. Put x = (−1)^(i+j)
and y = (−1)^(u+v). Index a left offset by l = 96 if h = 0 and
l = 0 otherwise. Index a right offset by r = 37 if k = 35 and r = 35
otherwise. The groups distinguish which arm has yet to be called in
the turn. The crossed cycles have [the two offsets on each side](crossed.py).
On legal cells their products and all mixtures at these same rates
take the form

    Pr(h,k,i,j,u,v) = t p q + A_l x q + B_r p y + C_lr x y .

Pooling can correlate the two offset choices. The four C entries need
not factor into the A and B entries. Membership in this family is the
hypothesis checked against the withheld cells at the other settings.

Put L = 3 − a − b and R = 3 − c − d. Begin with zero assigned weight.
At each step subtract the frequency already explained from the observed
frequency. Divide this remainder by the indicated response and add that
multiple of the corresponding column of the formula.

| Reading | Coefficient | Response |
|---|---|---:|
| Total probability 1 | t | LR − 1 |
| Left single l | A_l | −R |
| Right single r | B_r | −L |
| Mixed pair l,r | C_lr | 1 |

Each new column vanishes on all earlier readings and on its peers.
To verify the table, sum over legal cells. Each sum is affine in each
rate separately, so the [sixteen corner checks](outer.py) prove the
entries everywhere. All divisors are nonzero for rates below one.
The same check proves both payer balances of CROSSED for every such
distribution. The twelve measured vectors including normalization
have rank nine. Small changes of a positive mixture can therefore
vary any one of the eight readings with the other seven fixed.
Rational mixture weights are realizable by purchases of whole cycles.

Outside the family there is no general inverse. Moving positive mass
from (96,33,0,1,1,0) to (38,35,1,1,0,0) changes direction without
changing even one of the 31 unsigned readings. This is a mathematical
control. The timing failure below uses actual calls.

## A correction read from the issue books

At both A and A2 the measured rates are 25/64, 17/35, 144/329 and
19/47. The inverse predicts a shared mark frequency of 186837/293390
on both. A2 agrees. On A, all 48 directed cell probabilities and all
23 withheld unsigned frequencies differ. In particular the shared
mark occurs on **504856 of 792153** trial ends. The following checks
use the separate call words, before counting the joint table.

On turn t of 33 write X, Z and W for failures of calls to 96, 38 and
0 respectively. When 38 returns, let G be the number of its two
exterior arms whose latest calls failed. Set G to zero when 38 fails.
Observer 38 reads G by retaining both latest replies. Sum over the
common repeat of the three words. Subscripts − and + mean previous
and next turn of 33.

    Unmarked shared contact      C = Σ (X Z₋ + W Z)
    Excess absent at 33         Δ₃₃ = Σ [X (Z − Z₋) + W (Z₊ − Z)]
    Excess absent at 38         Δ₃₈ = Σ [X (G₋ − Z₋) + W (G − Z)]

Indeed when 96 fails the latest call to 38 is still the preceding
one. When 0 fails the new call is already on the book. Those two
failures give C when 38 also failed, and give the absent count for
payer 38 when it returned. At a failure of 38 the absent count for
payer 33 is X + W₋. Subtract C from each payer total to get the two
excesses. Each product sum needs only counts by residue modulo the
greatest common divisor of the two word lengths. Every compatible
pair of positions occurs once per joint period of that pair.

On A the measured books give 2,130 issues at 33 and periods 192,
710 and 35. Modulo 2 the 96 contributions to the excesses are −91
and −70. Modulo 5 the 0 contributions are +768 and +480. Thus C is
287297 and the excesses are **677 and 410**. Subtract
1087 ln(3/2) / 792153 from the unsigned left side in [CROSSED](CROSSED.md)
to recover its exact entropy balance. On A2 the excesses vanish.
The replay also reconstructs all of A from the separate response
counts by residue using [the cycle count](dense.py), checked against
a second enumeration one turn at a time.

This removes a timing assumption from an information measurement.
It supplies neither physical volume nor the measured change in
spatial boundary required to identify the gravitational source.
Run `python3 -IBS outer.py` to check both payment priorities.
