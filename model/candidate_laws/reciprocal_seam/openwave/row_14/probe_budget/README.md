# What do the nine holders keep after release?

**The nine occupied owners of the neutral preparation account for more
field work than the nine of the positive preparation.** The difference is
between 0.08380786 and 0.08431441 at every free wait on the two
[original releases](../../row_13/uniform_release/README.md).
It survives a common change of the energy zero per charge if every local
field account stays nonnegative. An independently priced lower stock at
the outside station puts a ceiling on that change.

[Plan and prior work](DESIGN.md) · [First intervals](receipt.json) ·
[Follow-up](FOLLOWUP.md) · [Tight intervals](tight.json) ·
[Arithmetic in Lean](Budget.lean) · [Alternative assignments](test_budget.py)

The [independent calculation](ALLOCATION.md) recovers the bounds. A different
division of work between endpoints also preserves the two calibration totals,
but the nine-owner difference then lies between −0.001345 and −0.000797.
The two accounts give a discriminating prediction for the outside owner.

## What the observers compare

Use the same [cyclic source](../../row_13/uniform_source/README.md),
delivery, sign and probe selections on the 80-owner Level 1 sphere,
release 20261203-electric-seams-v1, manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The preselected groups, exposure programme and c2–c6 of the
[specification](../../../SPEC.md#declared-construction) are supplied.
For N7 the nine are (6,20,9), (10,11,36), (37,39,78) and an upper
weak single is at 7. For P9 interchange 7 and 9, with a lower at 9.
N7 and P9 both contain six colours, two uppers and two lowers including
the probe. The three groups read zero in total for N and +e for P.
On either layout each probe outcome with the prescribed heralds has
probability 1/108 conditional on the two services and prepared tips.
The other outcomes do not enter these conditional means. We use
each of 81 equiprobable sharp charge words in each class, summing over
the 48 colour words per collar. The two other combinations of layout
and charge are controls.

After release the singles and vacancies undergo quiet primary repairs.
The owners continue their own records under c3. The intervals below
apply to a first terminal comparison after any such wait, independently
chosen on fresh copies. There are no repeated checks holding the nine
in place. The [exchange test](../../row_13/contrast_floor/README.md)
on separate copies exceeds 7.999999 at every wait on N7 and P9.
That identifies a joint signature on those preparations. The
[coherent separation limit](../../row_13/coherent_exit/README.md)
retains its own restrictions.

Each owner reports its signed outward sum, confirmed against opposite
seam readings. On copies compare the displacement work above the
same transverse vacuum in the [owner ledger](../sealed_transfer/centres.py).
Use the measured orientation, equal incidence on the two ends of a link
and the face contributions at that owner. The inference below needs
only the signed sums, graph, and an upper bound on the total excess over
gradient work. The [release calculation](../../row_13/uniform_release/measure.py)
gives that excess and a separate upper bound for every word. It includes
the residual radiation. This is an inference from computed record laws
on commissioned preparations. The analysis imports no archived outcomes
as predictions and requires no access to a simulator state at a later
time. There is no finite sample claim.

| Neutral minus positive | Nine owners | All except probe | Whole sphere |
|---|---:|---:|---:|
| N7 minus P9 | [+.08380, +.08432] | [+.09012, +.09028] | −.012472 |
| N7 minus P7 | [+.03565, +.03627] | [−.07690, −.07677] | −.168886 |
| N9 minus P9 | [+.05260, +.05312] | [+.08523, +.08545] | +.008588 |
| N9 minus P7 | [+.00445, +.00507] | [−.08180, −.08160] | −.147826 |

The first two columns are outward bounds in registered field work units.
Whole sums are rounded. Including the exterior lower in P9 reverses
the comparison with N7. Even giving N7 none of its vacant exterior's
energy and P9 all of its own leaves the nine-plus-exterior difference
above 0.01243459 before any charge adjustment.

## Why the bounds hold at any wait

Write D for outward incidence, C for oriented face boundaries, T for
the number of corners of each owner at each face, and A for face areas.
Use raw thirds for charges q. For each output word the displacement has
components E and B. Put X = E − CB/6. Since DC = 0, DX = q.
The [ledger](../sealed_transfer/centres.py) and
[area identity](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean)
give owner i the nonnegative share

    18 Wᵢ = ½ Σ incident Xₑ² + Σⱼ Tᵢⱼ Bⱼ² / 8 + (TB)ᵢ² / 72.

These are displaced-vacuum excesses. Summing gives the conserved
quadratic because TᵀT + 2CᵀC = 18A and the column sums of T equal 6A.
The least squared flux g at fixed q is the gradient Dᵀ(DDᵀ)⁺q.
Write X = g + y. Then Dy = 0 and g is perpendicular to y.
The whole charge-independent remainder above gradient work is
r = W − ‖g‖²/18. Its nonnegative terms include ‖y‖²/18.
A free comparison keeps q and W fixed.

For any aperture let H be diagonal with each link's fraction of selected
ends. Let Π be orthogonal projection onto the kernel of D.
The aperture gets gradient amount gᵀHg/18, a cross term
2⟨ΠHg,y⟩/18 and between 0 and r from the remaining squares.
Cauchy over the links **and** the 81 words puts the absolute mean
cross term below

    2 √(mean(‖ΠHg‖²/18) mean(r)).

[First pass](read.py) bounds the first factor by mean(gᵀHg/18).
[Refinement](refine.py) removes the gradient from Hg in exact arithmetic,
checks both orthogonality and divergence, then rounds roots up on a
10⁻¹² grid. The first bound alone left the sign under a charge adjustment
unresolved. For a single sharp output substitute the per-word upper
bound on r. The code checks the earlier whole-sphere gradient means
and calibrations before applying either bound.

## What the exterior stock fixes

At degree d the incident X values sum to the owner's q. Their squared
sum is at least q²/d. At either exterior station the lower has q = −3
and d = 3, so its unavoidable component costs 1/6 over the whole sphere.
It receives at least 1/12 itself. A neutral upper has no such minimum.
Removing just 7.484% of the compulsory component from P9 suffices
to reverse the N7 minus P9 whole comparison. Even removing it all
from P7 leaves the N7 minus P7 comparison negative.

Now let every owner add z times its charge in units of e to its field
account. This leaves every balanced total unchanged. In P9 the actual
word (1,1,0,1,0,1,1,1,−3,−3) in the listed site order with the probe
last occurs with probability 1/81. On that word owner 9 has at most
0.08370425 at any wait. Its adjusted price is W₉ − z. Requiring
nonnegative local shares for each sharp word forces z ≤ 0.08370425.
Hence the adjusted N7 minus P9 inner difference exceeds 0.0001036.
Counting **the same fraction** of all vacant owners on each arm interpolates
between the nine and the all-except-probe differences. Both lower bounds
clear the cap. [Budget.lean](Budget.lean) verifies this scalar implication.
The cap and the unshifted differences are inputs to the proof. Any error
in the difference plus the cap must stay below the quoted margin.
Allowing independent exterior shares as well as a charge change loses
that guarantee. At z = 1/12, counting no vacant owners for N7 and all
for P9 gives a negative difference. The same z reverses the nine-owner
difference on each of the three alternative pairings.

**Two calibration controls.** On separate sharp preparations a lone upper
in a vacant exterior has zero gradient cost. A lower at the outside
station with a colour at each of its three neighbours has unit incoming
flux on precisely those three links. The gradient comparison yields
1/6 in total and 1/12 locally for the lower. These reference openings
are supplied. Testing all three homogeneous colour choices leaves only
a multiple of charge among additive stock offsets that vanish on vacancy
and preserve *all* these totals. Indeed an upper must add zero and three
times any one colour offset must cancel a lower offset. Nonnegativity
on the reference lowers gives the tighter cap z ≤ 1/12. These are
exact field calibrations on the chart with specified openings.

**What would still reverse the inference?** Only matching the ten-stock
inventory permits adding 1/12 to an upper and subtracting 1/12 from a
lower. This keeps each local account nonnegative but lowers the nine-owner
difference by 1/6. The two calibration totals detect it. If matter carries
additional rest work, an extra 1/6 per occupied owner plus 1/6 per signed
unit charge also keeps every local price nonnegative and reverses the
assigned difference. It changes the absolute work relative to vacancy.
It leaves fixed-inventory whole differences unchanged. That is why the
field calibration cannot by itself establish a complete rest energy.

The [neutral marker](../neutral_landmark/README.md) gives positive
inner charge, while the [centre of this same ledger](../sealed_transfer/README.md)
gives negative inner charge. Identifying which centre follows a released
body, the total rest contribution and the light flavours remains open.
The chamber numbers at Level 202 have a different clock, exposure and
preparation. No transfer from those results enters this calculation.

## Replay

From the repository root with NumPy, SymPy, SciPy and NetworkX run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.probe_budget
d=model/candidate_laws/reciprocal_seam/openwave/row_14/probe_budget
python3 -B -m "$m.read"
python3 -B -m "$m.refine"
python3 -B -m unittest "$m.test_budget"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Budget.lean")
~~~

The Python scripts reuse the [paired comparison](../paired_work/compare.py)
for the grounded inverse and the source's charge-word convention. They
recompute the regional bounds. The release programme, detector and
budget identity are dependencies, with their original checks linked above.

The direct spot check in [test_budget.py](test_budget.py) uses the
deposited sphere, the [chart and launch](../sealed_transfer/measure.py)
and the original release coefficients. It evaluates each owner's
share with integer numerators on all 324 words at release and after
one free comparison. Both checks fall inside the all-wait intervals.
