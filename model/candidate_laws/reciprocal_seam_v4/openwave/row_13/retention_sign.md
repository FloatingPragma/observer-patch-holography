# Can a newly reunited pair of fragments explain the signs on a displaced ten?

**A first meeting of two independent teams fails the comparison. One earlier meeting already suffices to reproduce its positive sign.** The three exchange signs, displacement and charge pattern are read together. The result limits what one can infer about binding from such a return.

[Predicted rates](retention_sign.json) · [Replay](retention_sign.py) · [Integer and sign checks](test_retention_sign.py) · [Unrestricted meeting test](crossing_reference.md)

## One terminal observation

Use the [six signed launches](escape.md#one-launch-and-one-release) on holders 1557806156 through 1557806862. Keep both vacancies, the mobile companion, all eleven internal writes, the zero exterior and parked faces. These simulated follow-ups use the priorities of Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.

The ten initially occupy sites 1…10. On each fresh copy choose a left endpoint j uniformly from 3, 4, 5, 6. Stop just before its matching on the holders' aligned counts from release, including waits. For the sweep starting at 40 the respective stops are 41, 40, 43, 42. Make no earlier measurements.

1. Require the ten to occupy 0…9 or 2…11. In occupied order require two positive reports and one weak member per triple, followed by the companion. N has one upper and two lowers across the triples and an upper companion. P has two uppers and one lower with a lower companion. Any position within each triple is allowed.
2. Require positive ranks 3 and 4, counted from one, to occupy j and j+1. Keep their colour names unread.
3. On the six positive slots read the odd signs of swapping ranks 1 and 2, 5 and 6, and 3 and 4. The supplied comparison uses coherent exchanges, routing and undoing any intervening moves with their writes. These disjoint signs commute with one another and preserve the resolved layout.

Let a count the selected layout with both outer signs odd, and b additionally require the middle odd sign. All misses count, including the random choice of j. The following lower bounds are per million original attempts at the exploratory sweep starting at 40. Allow any mixture or coherent choice of the minority triple in the specified class.

| Launch and required terminal class | a | b | 100b−53a |
|---|---:|---:|---:|
| N | >69 | >40 | >200 |
| P | >116 | >71 | >620 |

Thus p=b/a exceeds .53. Even for arbitrary coherent combinations of **all six** inputs, accepting either terminal pattern, 2b−a exceeds 4.5 per million. Age matters. At sweep start 36 the matched P comparison has a negative direction for 2b−a.

These are strict integer minor checks on the rounded [36 frequencies per question](escape.md#how-36-binary-frequencies-suffice), here in billionths. An error ε per frequency including rounding changes each three-input form by less than 7ε and each six-input form by less than 16ε. At ε=10⁻⁸ the matched margins lose at most 153 × 7ε and the pooled margin at most 2 × 3 × 16ε, leaving the signs intact. This is a required precision for the simulation or a future experiment. It gives no independent enclosure of propagation error.

## What the middle sign rules out

For any mixture of product colours across the teams of three ranks each, conditional on the layout, both outer tests act within the teams. The surviving middle pair remains separable. Each product of single-colour densities ρ and σ then gives swap mean tr(ρσ)≥0, hence p≤1/2.

More specifically let D be the product of the two alternating triples in [the five-dimensional colour sector](octet.md). After an observed determinant split, all movements and turns within teams preserve D up to scalar until the next meeting of ranks 3 and 4. This also holds on coherent alternatives restricted to no such intervening meeting. D always passes both outer tests and gives p=1/3. The comparison excludes that first encounter as the sole source of the conditional readings.

A complementary test after the outer signs would find the shared octet with probability at least

    (√(2p/3) − √((1−p)/3))² > .03944     for p > .53.

Indeed the odd and even components of D for the middle swap have norms √(1/3) and √(2/3). Cauchy bounds the overlap with D by √(p/3)+√(2(1−p)/3), also for mixtures by purification. The outer signs fix D. The octet comparison and middle sign are alternatives on separate copies.

## A split that can imitate the sign

On separate runs at 36 record the indicated [balanced vacancy split](rank_gap.md) with both determinants, above the minimum electric price. At 40 select just the indicated layout, keeping all colour alternatives. Digits 0, 1, 4 and 5 mean vacancy, positive slot, upper and lower. Now use the same terminal test on the sweep starting at 40. Rates below are per million **successful splits at 36**, including losses at 40.

| Terminal class sought | Split at 36 | Layout at 40 | a | b | p |
|---|---|---|---:|---:|---:|
| N | 051110151144 | 050111151144 | 38.215 | 30.572 | 4/5 |
| P | 051110141145 | 050111141145 | 12.745 | 10.196 | 4/5 |

Both split rates exceed 0.5 per million on each of the six basis launches. Multiply by the respective split probability to compare rates per launch. The control mimics the sign, with a very different yield.

Each bond acts once per sweep. The vacancy must travel from 5 to 4 to 3 to 2, and all other unequal letters must hold to reach the indicated layout. At the last matching the positive ranks 3 and 4 meet. Subsequently only the right shift can pass. It needs the vacancy at 2 to move to 1, excluding the first two matching starts. The third start still has the first four positives at 3…6, so the chosen bond 6 fails. At the fourth start the selected bond 5 and the triple pattern require those same first four positives. Thus after the initial middle turn the relevant colour operations are the simultaneous turns of ranks 2 and 3 and ranks 5 and 6, followed by a turn on ranks 1 and 2. Outer pair turns contribute only phases after the outer odd projections.

For a swap S write T=(I+iS)/(1+i) and let R project onto both outer odd signs. Directly on the alternating tensors,

    ‖R T₂₃ T₃₄ D‖² = 5/6,     ‖(I−S₃₄) R T₂₃ T₃₄ D / 2‖² = 2/3.

Their ratio gives 4/5 **before** the next middle turn. Resetting the colours to D at 40 with the same layout weights gives 1/3. Thus one prior crossing can recreate the signal after a recorded split. A displaced, compact pattern with incoming shared colour excludes independent arrival under the stated conditions. Continuous identity in flight, a conserved binding price and the motion of an individual constituent remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.retention_sign"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_retention_sign"
~~~
