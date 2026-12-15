# What does the next vacancy cost?

**One rung is necessary and attainable on N. P gives eight rungs back.** Follow three groups from gaps of two and one vacant places to gaps of two and two. Their charges and three colour signs survive. The difference in switch payment includes an exterior effect. Removing the translation term gives increases of one and four respectively. This is a finite threshold for one specified separation after an opening has been recorded.

[Receipt](wider_gaps.json) · [Calculation](wider_gaps.py) · [Independent replay](test_wider_gaps.py) · [First opening](first_credit.md)

## 2a · Read the same free guide three times

Use the [two original low lines](release_gap.md) of each N and P, including mixtures and coherent sums. This is a simulated follow-up on release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the same parked companion 1557807087, faces, exterior and seven-visit order. Start at 446…455 before A. Each holder counts continuing records including waits. E has no active exchange in the occupied region at the three stops.

| After | Occupied triples or question |
|---|---|
| E12 | 444–446, 449–451, 453–455 |
| E19 | Are 447 and 452 both vacant? Ask 1557806144 and 1557806848. |
| E26 | 443–445, 448–450, 453–455 |

At E12 require the first price of 15 above the fixed prefix, charges in thirds (−1,2,−1) on N or (2,2,−1) on P and the [three even positive pairs](collective.md). Record the ordering of stock types within each triple, leaving the positive colours unresolved. Require the same ordering and signs at E26. These supplied comparisons commute with the price at their stops. Keep all trials, with no motion or feedback imposed between readings. Removing the records would permit different interference.

**Continuity.** Enumerate occupied sets by allowing stay and transfer at every occupied-vacant contact. Intersect the histories from E12 with those traced backwards from E26. At E19 there are 42 compatible layouts. Seven have both requested vacancies. On **every** contributing path through these seven, both boundaries stay open throughout the fourteen visits. Thus no active contact can exchange stocks between groups. All positive-positive turns within a group act as identity on its even pair. Other turns carry the pair in the same rank order. This certifies group continuity on this branch without assigning probabilities to unrecorded trajectories. Any one occupancy bit at E19 that retains a continuously separated alternative also admits a path closing a gap. This last control concerns occupancy support alone.

## 1 · A sharp bound after the first report

One rung is 1/108 radian per record on the [active price meter](switch_receiver.md). Use the same 444 × 9 rung subtraction on P at both ends, zero on N. For N with these group charges the two intergroup fields are −1 and +1. Both vacancies therefore cost one per place. Minimizing the eight compulsory cuts over the 27 weak positions gives 12. Further internal holes add nonnegative squares. Thus **any** idle report on the same guide and charges with both gaps at least two costs at least 16, independent of time, translation, internal rearrangement and phase. The bound applies to the joint charge and gap report. It gives no price for a branch without that report.

All successful E26 orders attain 16 on N and 7 on P. The first two triples translated one place left. A single extra gap cut costs one on either guide. P shortens the incoming field of −3 by one place, saving nine. In the [paired reversal comparison](relative_opening.md), each extra cut contributes s(s−Q) for left charge s and total Q. Here (s,Q)=(1,0) on N and (4,3) on P, giving +1 and +4. The paired score is a separate translation-independent comparison. It does not measure the actual forward bill.

## 2a · Does it happen, and who pays?

For each recorded E12 order propagate coherent amplitudes only on layouts that can contribute to E26. The omitted layouts have zero final overlap. For unequal adjacent letters, with Δ the change of squared cut on swapping them, exponentiate the two-site generator diag(0,Δ/108)+(π/4)(I−swap), in addition to the incoming electric phase. The tests reverse the order of disjoint gates and exponentiate their two absolute cut prices directly. Given an accepted E12 order the later joint probability is between **0.40 and 2.6 per million**. Resolving such a conditional frequency requires its own precision.

| Ideal comparison per original attempt | N above | P above |
|---|---:|---:|
| Accept E12 | 5 × 10⁻⁷ | 8 × 10⁻⁶ |
| All three reports | 10⁻¹² | 9 × 10⁻¹² |
| Also test initial A price above 16 and require yes | 2 × 10⁻¹² | 9 × 10⁻¹² |

The last row uses different copies. The binary A reading can remove destructive interference. The [four probes](release_gap.md) in the receipt use units of 10⁻¹² for the first row and 10⁻¹⁸ thereafter. Allow numerical errors of 10⁻⁸ per initial probability, 10⁻¹⁴ per complete probability and 10⁻¹⁰ per conditional probability. Reconstructing each two-line form costs at most four times the probe error. The tiny rates are predictions, with no claim of a physical sample resolving them.

The [same sharp supplier](first_credit.md) may start at E12. In a successful trial its terminal level changes by −1 N or +8 P, since the incoming price is sharp and the intermediate answers commute with their price. If the supplier starts instead **before A**, the high-price row gives a positive lower bound for finishing with a gain. The E12, E19 and E26 reports act within each total-price sector. Cauchy–Schwarz over at most 544 or 944 input prices divides the last row by those respective factors. Thus the sharp supplier gains more than .90 rung N or 22.49 P on successful trials at rates above 3 × 10⁻¹⁵ and 9 × 10⁻¹⁵ respectively. The earliest occupied site through 26 is bounded below by 438. Dropping the constant 438-link prefix for the bank, 17 cuts of at most 36 and nine possible occupied active pairs cost less than 2,400 rungs. A starting level of 2,400 within 0…4,800 with the required intermediate spacings and compensated phases suffices.

A net gain allows intermediate borrowing and stored launch energy. No bank reading is inferred for the unmetered histories. The comparison does not minimize peak supply, preparation or apparatus reset. It establishes a specific finite cost of widening and a test of identity through motion. It does not show persistent breakup at arbitrarily large separation, spontaneous binding below a total-energy threshold, mass ordering or an absolute rest energy. [OW-04](../row_04/SCOPE.md) retains its original domain.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.wider_gaps"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_wider_gaps"
~~~
