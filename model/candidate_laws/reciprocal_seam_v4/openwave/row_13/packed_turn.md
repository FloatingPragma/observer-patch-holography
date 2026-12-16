# Do the colours still answer together when both ends report a hit?

**At count nine, more than 21% of N hits or 22% of P hits require all six
colours in every ensemble decomposition.** Three local letters also reveal
the placement phase, four visits before the [two end bits alone](packed_phase.md).
A weaker recurring signal excludes a permanently independent left and right
colour group on this finite guide.

[Joint weak positions](packed_nine.md) · [Receipt](packed_turn.json) · [Calculation](packed_turn.py) · [Independent checks](test_packed_turn.py)

## 2a · Stop a fresh copy once

Use the [packed release](packed_release.md), Level 202 radius 7,904, release
`20261203-electric-seams-v1`, inherited manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Keep faces parked, exterior zero, companion 1557806159 upper on N or lower
on P. On the twelve holders in receipt order start before A. Use every
registered contact and electric write, including waits. At the ninth
continuing record (ABCD ABCD A) 1557806156 and 1557806862 each report
occupancy. Let J be the frequency of two hits.

Use the [phase test](packed_phase.md) inputs. Placement Bⱼ starts at slot
j=0…3 with stock word CCUCCDCCD on N or CCDCCUCCU on P, vacancies elsewhere.
C, U, D have charges 1, 0, −3 in thirds. Entering flux is 0 or −3 respectively.
On the six C ranks in order prepare the normalized colour determinants
det(123) det(456). Allow every mixture and coherent sum of those four
placements in one inventory. Supply the launch, matching of clock records,
terminal stock readings preserving colour, and aligned bases. These are
calculated follow-ups. Record preparation rejects separately and keep every
admitted trial. No intermediate measurement is used.

At the stop, locate the positives in order. On ranks **1, 2, 6** draw one
of the [24 ordered settings](../row_26/three_bases.md) uniformly. For
the three reported columns u,v,w pass if
Im(⟨u|v⟩⟨v|w⟩⟨w|u⟩)>0. Count T for a pass **and** both endpoint hits.
This assumes storage until the ranks are matched. Alternatively draw
independent bases locally, weight distinct settings by 64/24 and score
repeats zero. On fresh copies use one common random basis from the same
four and count each pair equality together with the two hits as eᵢⱼ.

| Launch (B₀+z B₁)/√2 | J at all four phases | T(+1)−T(−1) | T(+i)−T(−i) |
|---|---:|---:|---:|
| N | .5568608792 | .00009072459609 | −.00016355211094 |
| P | .5608210094 | .00011684839406 | −.00015651780694 |

An unread orthogonal mark of placement erases both contrasts while
preserving J. It does **not** remove the six-colour conclusion below.
Reversing the ordered triple complements the pass on each hit. Suppressing
only the exchange of positive ranks 3,4 whenever served keeps the two
determinants intact, since every other colour turn preserves their ray.
Then T=J/2 regardless of motion.

## 1 · An inequality allowing all rearrangements

Write Sᵢⱼ for a colour swap, R=S₂₆ S₁₂ and O=i(R−R†)/√3. The calibrated
letters give the joint mean X=4J−8T of O with the hit. The common-basis
test gives joint swap means 4eᵢⱼ−J. Thus the measured quantity

    F = 12J − 8T − (8/3) Σᵢ<ⱼ eᵢⱼ

is the joint mean of O−(2/3)(C+3I), with C the sum of all fifteen swaps.
**F≤0 for mixtures of products across any nonempty division of the six
terminal colours**, including interleaved and layout-dependent divisions.
This test permits nonsinglet alternatives.

Indeed O commutes with the singlet projector P, has norm at most one
by R³=I and is purely imaginary. The [swap spectrum](tagged_open.md)
gives C+3I≥3(I−P). For a unit product ψ let p=‖Pψ‖². We show that the
absolute O mean is at most 2(1−p). If p≤1/2 this follows at once. Otherwise
the normalized projection has squared overlap p with ψ. As in the
[wide-guide test](packed_colour.md), a Schmidt weight above 1/2 on a
singlet forces an invariant ray on the smaller side by common SU(3)
symmetry. Only three versus three permits this, on its determinant.

Write Pψ=zD+v for this division's real normalized determinant product D
and v orthogonal to D. Let x=|z| and y=‖v‖². A singlet perpendicular
to D has neither local determinant component, since either would force
the other. Its largest Schmidt weight is therefore at most 1/2. If a,b
are the local determinant overlap magnitudes on ψ, then x=ab and

    y ≤ (1−a²)(1−b²)/2 ≤ (1−x)²/2.

This follows by testing the normalized v against the remaining product.
Since D has zero O mean, the absolute mean on ψ is at most
1−p+y+2x√y ≤ 2(1−p), using 2y+2x√y ≤ 1−x². This proves the inequality.
The score operator is at most I on every input, so **F/J** lower bounds
the weight outside all such products in every decomposition on hits.

For the registered launches P is preserved, hence F=X. The calculation
compresses J and X to the four placements with the exact determinant
Gram matrix. It retains the full electric phase and replaces each active
link's phase by its exact two-order column. At 144-bit ball precision
each diagonal minus the sum of off-diagonal magnitudes exceeds .043 for
X and .002 for X−fJ with f=.21 N or .22 P. This proves the bounds for
all allowed coherences, including mixtures with an untouched reference.
Complex entries in the receipt have error below 10⁻¹⁴ per component.
Absolute error ε per measured rate costs at most 60ε in F−fJ, and 2ε
per phase difference. Thus ε=.00003 suffices for both comparisons.
This assumes matched copies and budgets all errors including sampling.

## 1 · A recurring, less selective test

On this same path, in **every 56 visits** some stop including the initial
one gives a probability above **1.42 per million** of a repeated letter
among positive ranks 1,2,3 in a common basis. This allows any singlet
input in either inventory. Use fresh unmonitored copies at the 57 stops
without conditioning on endpoint hits.

Apply the [contact bound](rank_meeting.md#1--no-perfectly-separated-sector-on-the-finite-guide)
to positive ranks 3 and 4. Rank 3 can occupy 2…8. Each link serves once
per four visits. With c the largest contact probability in the window,
the same forward or backward transfer bound gives
pₜ(x)≤c+6 max pₛ(x+1) for its position probabilities, |s−t|≤4.
The absolute cut-square change is at most 32 in these inventories, so
squared transfer is at least .49. Iterate from the midpoint out to
4×7 visits and sum the seven positions. This gives
c≥1/[Σᵢ₌₁…⁷(6ⁱ−1)/5]=1/67183.

On the singlet the repetition effect compresses to 3(I−|D⟩⟨D|)/4
for D on 123 and 456, as checked with integer determinant products.
The served 3,4 event is identical before and after that visit. Other
simultaneous turns preserve D, while the 3,4 turn gives overlap
|(1+i/3)/(1+i)|=√5/3 since its swap mean is 1/3. The two rank-one
projectors therefore sum to at most (1+√5/3)I. The larger unconditional
repetition probability at the two stops is at least (3−√5)c/8.

A singlet product divided spatially with positives on both sides would
force precisely D and no repeats. This late test still allows interleaved
divisions. Neither test proves localization as the walls recede, retention
of a particular weak member, or a breakup or rest energy. The
[OW-04 comparison](../row_04/SCOPE.md) uses another inventory.

From the repository root with one BLAS thread run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.packed_turn"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_packed_turn"
~~~
