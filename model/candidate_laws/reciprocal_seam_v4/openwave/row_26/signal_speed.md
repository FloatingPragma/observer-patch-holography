# How fast can the whole positive score move?

**At most √(3/7) ≈ .654654 places per visit.** This uniform limit is
sharp on the six-holder guide. Across the four visits of the
[bend comparison](bend_action.md), the sharp mean speed falls to
.611454 rounded up. Its one-place shift per visit occurs in the
difference of two readings. Even a stationary reference can give that
difference.

[Five-stop records and bounds](signal_speed.json) ·
[Exact calculation](signal_speed.py) · [Launch checks](test_signal_speed.py)

## 2a · Compare centres at two stops

Use the Level 4 follow-up, 288–291–290–481–483–480 indexed 0…5.
Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep equal charges, fixed exterior, parked faces, supplied colour
alignment and equivalent preparations. Alternate B on 01,23,45 and
A on 12,34. Each holder counts continuing records including waits.
Use fresh copies at each stop without intermediate observations.

Use the [same terminal comparisons](bend_action.md). A match rate c
in the four common bases gives odd probability 1−2c. At each interior
site add its active odd probability to twice the odd probability on
the other edge after an isolated active turn. Each endpoint takes
twice the odd rate on its only edge, also during a wait. Let these
six nonnegative scores be qⱼ. A uniform colour has all scores zero.
The zero here refers solely to this exchange reading on occupied
holders. There is no subtraction of a positive baseline.

Write Q = Σqⱼ, X = Σj qⱼ. The [balance](stress_balance.md) preserves Q.
For Q > 0 the velocity across n visits is (Xₙ−X₀)/(nQ). The following
sharp bounds apply to its absolute value for any three-colour input.
The decimals below are rounded up.

| Visits | B first | A first |
|---:|---:|---:|
| 1 | .632456 | .654654 |
| 2 | .637113 | .637113 |
| 3 | .620420 | .632456 |
| 4 | .611454 | .611454 |

The one-step values are √(2/5) and √(3/7). The four-step value is
the square root of the larger root of 143360z²−70912z+6473 = 0.
Single-marker preparations attain every entry in both directions.
For longer windows add the bounds on displacement in blocks of four
and a final shorter block, then divide by n. Also use 5/n from the
ends. These longer bounds need not be sharp. The separate position
reading of a marked letter has one-visit bound 1/√2, the norm of its
position change on each active pair. The score and letter are
different comparisons.

## 1 · Exact finite test of the bound

Write P=(I−Swap)/2 and T=(I+i Swap)/(1+i). On interior holders the
score operator is Pₐ + 2Tₐ†PᵦTₐ, with a active and b the other edge.
Use the endpoint rule above. Pull the final moment back through the
actual ordered product U. Set D=U†XₙU−X₀, writing the moments here as
operators at their respective stops. The sharp speed is the largest
absolute generalized eigenvalue of D against nQ off the null space.
Any vector of zero score is symmetric on each active pair. All
isolated turns then fix it and the other odd probabilities must also
vanish. Thus the null space is precisely the fully symmetric sector.
It contributes zero to both moments.

It suffices to check the 90 words with two of each colour. A violation
would give a negative eigenvalue of one of n v Q ± D in a fixed
colour-count sector. Summing over ways to replace one instance of a
colour of count k by one of smaller count l commutes with all position
permutations. This map L is injective there since
‖Lx‖²−‖L†x‖²=(k−l)‖x‖² by cancellation of the distinct-position
terms. Repeated replacements carry a violation into the checked sector.
The inequality then covers mixtures and attached reference systems by
linearity.

Reflection preserves Q and reverses D since reflecting a moment gives
5Q−X and U preserves the total score. In each sector use reflected
sums and differences as bases. Remove one even coordinate to choose a
representative modulo the constant vector. Let Q₊ and Q₋ be the two
positive blocks, C the even-by-odd block of D. The nonzero squared
speeds are the eigenvalues of

    Q₋⁻¹ C† Q₊⁻¹ C / n².

The calculation uses real block matrices for Gaussian integers with
all turn denominators retained. It checks conservation and the zero
diagonal blocks of D exactly. For each table entry it computes the
characteristic polynomial on the six one-marker words and separately
on the 90 balanced words. The former equals (z p(z))² for a
monic quadratic p. The latter is divisible by the
square of that characteristic polynomial. Every coefficient of the
quotient at z = 9/25 + u is strictly positive. It has no root at or
above 9/25, while p changes sign between 9/25 and one. The larger
one-marker root therefore supplies the exact optimum. The test
independently constructs the maximizing marker waves and checks the
terminal scores. No fit to the pulse is used.

## 2a · What subtraction can change

For the [plus and minus launches](bend_action.md), the respective
totals are 9/4 and 7/4. The changes of first moment in four visits
are 17/4 and 9/4. The two speeds are **17/36 and 9/28**. The
difference profile alone has weight 1/2 at 1+t for t = 0…4, hence
unit speed.

* Even an arbitrary common static subtraction leaving both profiles
  nonnegative at all five stops can remove at most 1/2. Their joint
  pointwise minima in sixteenths are (0,2,1,1,2,2). The residual
  speeds therefore cannot exceed 17/28 and 9/20. In particular the
  minus arm is itself changing.
* A **new** pair of preparations uses the uniform mixture of the six
  single-marker locations as reference. It is stationary and gives
  (2,3,3,3,3,2)/6 throughout. The two earlier launches are orthogonal.
  Resolve the uniform mixture in a basis containing both and replace
  the minus component by plus at its weight 1/6. This positive
  preparation has excess 1/12 precisely at 1+t. Its full total is
  11/4 and its full speed is **1/33**. Thus subtracting a genuine
  stationary expectation can also yield unit speed. Such a difference
  cannot itself be an independently evolving positive score on this
  guide.

With absolute error ε per match rate, Q costs at most 32ε and the
moment about address 2.5 at most 44ε per stop. For the original pulse,
compare the difference of the two arms' moment changes with
4 × .612 times their total-score contrast at launch. The margin
is .776. The combined error is at most (176 + 4 × .612 × 64)ε, so
.001 suffices under the stated calibrations. This avoids division by
a poorly resolved total.

## 2b · Scope

The distances are ordered path indices. The guide bends in the
[measured chart](../row_27/folded_guide.md). The bounds concern a
centroid of recorded scores and do not set the speed of a first
arrival, a signalling limit or a physical speed in metres per second.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.signal_speed"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_signal_speed"
~~~
