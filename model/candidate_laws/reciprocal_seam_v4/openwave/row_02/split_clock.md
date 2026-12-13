# Can a single free visit read a difference between a double and two singles?

**One optional free visit resolves the sign of a phase added during a
parked hold.** The two holders must first record where the lower went,
then measure only the second holder’s charge after the inverse echo,
preserving coherence between the alternatives that leave that holder
neutral. After recombination they score every blank as zero and compare the initial
bit with the final charge on all other trials. Readings at different
hold lengths give a relative rate modulo 2π if the added rate is constant
and the apparatus offset is fixed. A drift of the written collar contributes
to the same rate. The registered field-only hold predicts zero.

The [earlier comparison](../../../reciprocal_seam/openwave/row_02/coherent_reference/split/README.md)
used two driven phase settings. Here a normal v4 visit provides the second
reading. Neither comparison fixes the absolute price of one single.

[Simulated counts](split_clock.json) · [Experiment](split_clock.py) · [Controls](test_split_clock.py) · [Charge calibration](../rest_reference/coherent_cost.md)

## What the holders record

Use the same Level 202 pair 1559614104 and 1559614128 as the calibration,
radius 13,952, seed 2026120202, release 20261203-electric-seams-v1,
manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07.
The archive supplies the address and initial double and vacancy.
The trials use fresh copies, a single isolated link oriented from the former
double to the former vacancy, incoming setting f = 0 or −1 in thirds,
and the same fixed residual (−3−f,f) in both arms of each trial.
Hold spectators fixed and give the two observers a continuing record
programme. Compare matched counts on their own clocks.

1. Open the strict pair and record r = +1 for s = LU, −1 for m = UL.
   L denotes the lower, U the upper. Their link readings are f and f+3.
   Keep the two collar coins private. Finish primary service before the echo.
2. Apply the [c1 inverse](../../../reciprocal_seam/SPEC.md#declared-construction).
   The second holder records only whether it is charged. The neutral
   outcome retains both the blank b = DV and s. Park the stocks for n
   continuing comparisons, with the electric factor of c4. Another
   ordinary service would split b and spoil the test. No such service
   or free matter visit occurs in this hold.
3. Apply the forward echo and read the blank flag. A blank scores zero.
   Release the two singles on every other outcome. On separate copies
   score r times +1 for s or −1 for m immediately or after **one**
   [v4 visit](../../SPEC.md#the-local-comparison). Keep both middle
   outcomes and every miss. The blank fraction is 1/4.

The inverse and forward echo, indistinguishability of b and s during the
neutral hold, alignment of the counts, and transfer into the v4 reader are
apparatus assumptions. The parked branch carries a double. It is never
evolved with a rule defined only on vacancies and singles.

## How the free visit reads the sign

Write u = (m−s)/√2 and v = (m+s)/√2, with the electric writes and the
private equal coin factor included. The [booked completion](../../../reciprocal_seam/openwave/row_02/coherent_reference/measure.py)
exchanges b and u and fixes v. The replay extracts the actual five-dimensional
block, retaining the two coin values on each written arm. After the first
reading and inverse, the normalized vector is (v−rb)/√2. During the hold
b and s have exactly the same charges and electric field. Their electric
factors cancel for any common f. Let s acquire an additional factor
exp(−iθ) relative to b. The charged middle outcome m never interferes
with these alternatives.

After the forward echo the neutral history contributes the unnormalized
single-pair vector −ru/√2 + exp(−iθ)v/(2√2). The charged history has no r
dependence and cancels in the signed average. Let Cₖ denote the average
over all attempts after k reader visits. The [two sharp flip rates](../rest_reference/coherent_cost.json)
p₁ and p₂ calibrate both coefficients on the short positive branch.

    2 C₀ = cos θ
    2 C₁ = (1−2p₁) cos θ + √p₂ sin θ

Indeed in s,m order take Z = diag(1,−1), X the full exchange,
d = (2f+3)/72, g = π/4 and w = √(g²+d²). Up to a scalar the visit is
R = cos(w) I + i sin(w)(gX+dZ)/w. The u,v off-diagonal entry of R† Z R
is −(1−2p₁) − i g sin(2w)/w. The latter coefficient has magnitude √p₂.
Its sign requires g positive and 0 < w < π/2 here. Changing that sign
reflects the inferred phase. The control at f = 70 checks the reversal.
An unread copy of the blank at the middle destroys both correlations.

## A held prediction

Set θₙ = β+nχ. From n = 0 and 1 take the difference of angles modulo 2π.
This removes a fixed apparatus phase β. Predict both readouts at n = 3
from 3θ₁−2θ₀. Both planted rates include a 0.37-radian common offset.
They are deliberate changes to the hold. The ordinary field-only hold
gives χ = 0 by construction.

| f | Planted χ | Recovered χ | Predicted C₁ at n = 3 | Recorded C₁ |
|---:|---:|---:|---:|---:|
| 0 | 0 | 0.000014 | −0.000628 to 0.001293 | 0.000283 |
| 0 | +1/36 | 0.027811 | 0.218025 to 0.219957 | 0.218927 |
| 0 | −1/36 | −0.027863 | 0.140397 to 0.142331 | 0.141472 |
| −1 | 0 | 0.000031 | −0.000874 to 0.001047 | 0.000024 |
| −1 | +1/36 | 0.027828 | 0.218064 to 0.219996 | 0.218984 |
| −1 | −1/36 | −0.027777 | 0.140431 to 0.142365 | 0.141394 |

Each recovered rate has circular error below 0.000725 radians per
parked count under the sampling model. The simulation samples totals
for 2³¹ trials per bank. For independent trials within each bank,
Hoeffding on scores in [−1,1] and a union bound over 48 banks give
99% simultaneous coverage. Combined with the earlier 99% calibration
this gives at least 98%. The code propagates coefficient and score
intervals into a disk of radius e around the estimated complex reading z.
It rejects a disk containing zero or missing the unit circle. Otherwise
the angular error is at most asin(e/|z|). The prediction bounds use the
two angle errors multiplied by 3 and 2, plus the coefficient errors.
The extra 10⁻¹⁰ pads cover rate rounding to twelve decimals.

## What still cancels

Allow additive hold prices W per weak single and D per double above
vacancy. An uncalibrated phase γ per count of the written collar gives

    χ = 2W − D + γ.

The replay compares **every joint outcome** for three choices. A price
of 1/72 per weak single, a collar drift of 1/36 alone, and prices
W = 1/72 + 1/2 and D = 1 all agree. The comparison cannot allocate the
difference to material and apparatus. Without the weak-block assumption
the observable combination is the sum of the two single prices minus
the double price, with the same collar ambiguity.

Even grant an independent collar calibration and the [held-code
difference](../../../reciprocal_seam/openwave/row_02/coherent_reference/split/REFERENCE.md)
W−C for colour price C. On resolved branches the two differences then
leave exactly (C,W,D) → (C+λ,W+λ,D+2λ) in this additive class. With γ
free, an arbitrary further change of D can be absorbed into γ.

### Can repeated openings fix the common price?

**Equal-load comparisons with matched exposure leave the common price
free, even if the two arms split and recombine different numbers of times.**
The [load check](../../../reciprocal_seam/openwave/row_02/coherent_reference/README.md)
covers all 55 primary terms, 49 full exchanges and 142 nonzero echo
entries. Each preserves total material load N including references.
Port exposures act within a load. The v4 generator adds squared link
readings and full exchanges, so also commutes with N.

For a history h let T(h) be the sum of the exposures to the common price,
counting the entire closed preparation. Adding λ per unit of load
multiplies its amplitude in a sector of load N by exp(−iλ N T(h)).
When N T(h) agrees on all alternatives that can interfere, this factor
pulls out of the sum for each outcome. Apply the same argument after
each classical feedback decision. It covers any finite number of visits,
echoes and held references. Unequal exposure of singles by itself does
not help. A parked double carries two units throughout.

A private collar carries no material load. Even an independent calibration
of its drift γ would leave the common shift intact. A [neutral upper used as a second
store](../calibration/STORE.md) carries one unit despite its zero charge.
Including the supplying store restores the same total. An independent
price reference sensitive to unequal total exposure, or a proved
relation to measured inertia, would supply new information. No reading
here sets the electron or baryon rest-energy scale.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
.venv/bin/python -B -W error -m "$m.split_clock" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_split_clock"
~~~
