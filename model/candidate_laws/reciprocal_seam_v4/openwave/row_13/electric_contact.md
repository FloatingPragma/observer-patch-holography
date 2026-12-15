# Can a sharp unsplit preparation cost less than every screened division?

**No on this uniform survey with the two alternating colour tags.**
Even coherent mixtures of touching screened groups and layouts with no
screening cut cost more than an available separated preparation. The
comparison uses the same nine mobile members within each inventory.

| Inventory | Every unsplit input costs at least | Minimum separated price | Saving above |
|---|---:|---:|---:|
| N | .391000 | [.376588, .379430) | .01157 |
| P | .614000 | [.593816, .598520) | .01548 |

[Integer checks](electric_contact.py) · [Receipt](electric_contact.json) ·
[Alternate charge-word check](test_electric_contact.py) ·
[Quartet floor](shape_floor.md) · [Moving test](mobile_threshold.md)

## 2a · Ask the same question at one stop

Use the [Level 202 path](neutral_reach.md), radius 7,904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Park 1557807087 and number the remaining holders from 1557807085 to
1557806862 as 0…455. Keep faces parked, exterior zero and reciprocal
writes active. These are simulated follow-ups. Count continuing records
including waits from release before A.

Use six positives in either case. On N add two lowers and one upper
and park an upper. On P add one lower and two uppers and park a lower.
All other places are vacant. Require no charge at 0 or 455. Require the
first three positives in order and the last three to pass their separate
[alternating tests](singlet_cuts.md). This constraint goes beyond a
collective six-colour singlet. The old incoming lines need not pass it.

Between consecutive charged places ask if a neutral holder, including
a vacancy, sees zero field on both sides. Count the preparation as
**separated** if such a holder exists, **unsplit** otherwise. The only
possible separating cut follows the fourth charge on N or the third
on P. A zero cut between neighbours still counts as unsplit. The table
requires the named outcome with certainty on independently prepared
copies. It does not sort trials by measuring the layout before pricing.

On separate copies use the [uniform terminal survey](shape_floor.md)
at the same stop, in radians per continuing record. Ask the suppliers
to switch to a uniformly drawn A…G and read the price without taking
another visit. This averages the duration generators on one common
input. The mobile price is the sum of the 455 squared cuts divided by
108 plus γ=π/28 times the sum of I−Swap on the same links. Subtract
only the parked link throughout. Restoring that constant adds zero
on N and 9/108 on P. No extension squares are removed.

## 1 · Why the unsplit price has a floor

Take the norm at each charge layout as in the [quartet proof](shape_floor.md).
Each allowed exchange of unlike charges or a charge with a neutral
contributes at least γ times the squared difference between these norms.
The bound allows arbitrary phases, entanglement and upper positions.
Keep the following contributions and discard only nonnegative terms.

* Keep every internal electric square and all neighbouring positive
  and lower exchanges. Keep coherence when the exchange changes the
  screening cut. For adjacent positives in one tagged triple retain 2γ.
  Across the two triples retain 2γ/3. Each alternating triple has a
  one-dimensional colour space and one-site reduction I/3, so the swap
  across them has expectation 1/3. Neighbouring lowers cost zero.
* If screened groups touch, moving either inner flank into a neutral
  place away from the contact produces a forbidden gap. Keep γ for
  each such exit. This diagonal cost survives because the target
  amplitude is zero.
* Keep motion of the last charge on both guides and the first on N.
  Label its distance to its neighbouring charge by d. Within 1…7 retain
  the nearest-neighbour squared differences. Drop the crossing to 8
  and all motion beyond. For d≥8 retain the electric price of distance
  eight. An attempted move into a forbidden guard still pays its
  diagonal, so extending this coordinate by zero is allowed.
* On P an incoming cut of −3 costs 9x/108 before the first charge at x.
  Combine this with its leftward mobility. If x=1, hopping into 0 costs
  γ. Every layout at x=2 has a hop to x=1. Bound its squared difference
  by charging −1/8 at x=1 and +1/9 at x=2, in units of γ times the
  respective weights. This is the inequality 2ab ≤ 9a²/8 + 8b²/9.
  For x≥3 discard the hops. The minimum of 9/108+7γ/8,
  18/108+γ/9 and 27/108 exceeds .179. Use .179 for this whole term.

The other five spacings each matter only through touching versus
non-touching. Lower each non-touching distance to two in the electric
price. Remaining hops leave those five spacings fixed. Grouping the
discarded coordinates by norms again bounds differences from below.
This gives 128 N blocks and 64 P blocks including the outer tails.

In units 1/(108 × 10⁶) round γ down to 108 × 112199 throughout the
retained positive exchange forms. In each block write the matrix as
diagonal minus this integer times the hop adjacency. The calculation
finds a strictly positive integer vector u for which every component
of the matrix times u is at least the stated floor times u. The
[weighted square inequality](shape_floor.md) certifies the result on
all columns. The independent test reconstructs each of the 42,240 rows
from actual words, including the tail boundaries.

## 1 and 2a · The alternative on P

N uses the [existing separated bounds](shape_floor.md). On P, the
first three charges in a separation must be positive. They screen the
parked lower and leave a neutral quartet on the other side. Use
the same zero-extension argument as on N for independent lower bounds.
The quartet costs at least .188294. For triple positions 1≤x<y<z the
electric numerator is 5x+3y+z. The exchange diagonal in units of γ
is six since two adjacent positives pay twice. Each legal hop has
off-diagonal coefficient −1 in the norm comparison. Past z=34 the
electric numerator is at least 46. Drop the crossing at 34 for the
lower bound. The 5,984-row certificate gives .405522. Restoring the
missing diagonal and rounding γ upward, the same normalized vector
has price below .405527.

Prepare this triple on 1…34. Keep 145…380 vacant. Put the quartet
on 381…454 using the [same shape vector](shape_floor.md) and modes
one and two of the 50 allowed first addresses. Put an upper on each
of 36…89 and 91…144. On each interval combine normalized sine modes
one and two to give squared amplitude sums one and three respectively.
The two [neutral removal moments](free_sector.md) are then 1+3 and
4 × 1 × 3 as required on P. As on N the two columns projected into
each removal sector remain orthogonal with the incoming weights. The
same supplied reflection can prepare either pair from the respective
two low lines without recording the line. All guard contacts included,
the P trial costs less than

    .405527 + .188296 + 10 × .112200 × (8/55² + 4/51²) < .598520.

**Boundary control.** Displace just the left group one place away
from the parked side into free space, retaining a spare neutral buffer
on either side of its support. All other supports stay disjoint.
The survey exchange mean is unchanged. The P electric reading rises
by exactly 9/108. Translating a screened N quartet gives zero. A
sharp triple at 2,4,8 and a quartet well beyond it suffice for the P
control. The ordering on this uniform price scale depends on exterior
screening. It cannot be assigned to two rest masses.

## Scope of the exclusion

For an unsplit probability 1−e and corresponding table floor b, a
conservative mean lower bound is

    max(0, √((1−e)b) − √(167e))².

Apply the reverse triangle inequality to the two parts after the square
root of the price, using the [whole-inventory bound](neutral_reach.md).
Even at e=10⁻⁸ the two lower bounds exceed .389 and .611. Allowing
another .001 price error on each comparison still separates the ideal
predictions. These are required precisions on the prepared ensembles.

The result excludes a positive gain from a certain unsplit preparation
under this survey and these colour and wall conditions. The two
registers are independent of the chosen fitting vectors. The result
does not bound the minimum of a launch coherent across the split
question, require the sign tests under all free visits, or equate
the survey with conserved energy. A switch or pulse can demand more
during preparation. Free breakup and the ordering of physical rest
energies remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.electric_contact"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_electric_contact" "$p.test_shape_floor"
~~~
