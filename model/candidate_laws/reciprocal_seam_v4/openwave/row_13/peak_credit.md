# Can the supplier break even without ever lending?

**For the [idle-gap endpoints](idle_gap.md), a single earlier bank bit certifies a loan even when the net charge to the supplier is zero.** Recording that bit leaves each specified success probability unchanged. There is a counterexample to using the same bit on every P opening.

[Calculation](peak_credit.py) · [Marks, holders and bounds](peak_credit.json) · [Independent checks](test_peak_credit.py)

## 2a · One extra reading

Use the same two lines on each guide, the same initial G price and tag test, and the same terminal triples at **443–445, 448–450 and 453–455**. These are simulated follow-ups on the Level 202 path of radius 7,904, parked companion 1557807087, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The holders from 1557806200 through 1557806862 in receipt order count all 26 continuing records, including waits. Keep all exterior conditions and switches G→A through E26.

A rung is 1/108 radian per record. Keep the 444-cut prefix subtraction of [the original test](idle_gap.md). Supply its [conserving switch and bank](spread_bank.md#how-the-instrument-pays), sharp starting level and 2,400-rung guards. At the chosen mark, just after the switch, record only whether the bank's loss since launch meets the threshold. Preserve coherence within each answer. This measures whether the current matching price reaches initial price plus threshold. Neither the terms on individual links nor the actual level within a bin may leak out.

| Tags | G → E26 price | Net supplier loss | Mark | Certified loss there, at least | Joint rate above |
|---|---:|---:|---|---:|---:|
| N | 12 → 16 | 4 | C24 | 4.98 | 1.8 × 10⁻¹⁰ |
| N | 16 → 16 | 0 | C24 | .98 | 6.9 × 10⁻¹⁰ |
| P | 30 → 24 | −6 | B2 | 1.98 | 4.2 × 10⁻¹¹ |
| P, negative group ends in middle | 30 → 30 | 0 | B2 | 1.98 | 9 × 10⁻¹¹ on line one |

Counts include initial misses. The first three lower rates cover coherent sums and mixtures of each pair with the [original numerical allowances](idle_gap.md). They transfer exactly to the ideal binary reader by the following support argument.

## 1 · Why the cheaper answer cannot contribute

At every visit a basis word can only stay or exchange on disjoint active links. Include every such possibility, ignoring phases, colour restrictions and cancellations. Start with any nine of 446…455 occupied. Retain all reachable layouts at each visit. From the specified terminal words reverse the same choices through the marked visit inclusive, intersecting with these forward layouts before each visit. This overestimates the contributing inputs at the mark.

For a word w write R for its electric price. Let Sᵢ exchange link i and let Δᵢ be diagonal with entries R(w)−R(Sᵢw). A swap changes only its own cut field. On an orbit of the matching the price is

    R − Σ Δᵢ/2 + Σ (g + Δᵢ/2 − g Sᵢ),     g = 27π.

The first term including the subtraction is constant on the orbit. The link terms commute. Since Sᵢ reverses Δᵢ, the square of Δᵢ/2 − g Sᵢ is g² + Δᵢ²/4, even with exchange signs on the colours. Thus every eigenprice is at least

    R − Σ (Δᵢ/2 + Δᵢ²/672),

using 8g > 672. This bound is constant throughout the orbit. It also holds on a restricted colour sector. The minimum numerator over the compatible words is 11414 at C24 on N and 21494 at B2 for both stated P outcomes, with denominator 672.

The cheap projector stays within each matching orbit. An orbit touching a reachable input and able to feed the specified endpoint would have been retained above. On each such orbit the cheap projector vanishes. Hence the cheap answer has **zero terminal amplitude**, and the expensive answer gives exactly the original terminal amplitude. This proof requires no intermediate layout record.

## How much can N rearrange?

At E26 require at least two vacant places between ranks 3 and 4 and between ranks 6 and 7. Allow arbitrary internal spacings, any order of the three charges and any colours, retaining two positives and one weak member per group. There are 85 reachable layouts by occupation support and 6,885 candidate words. Only 16 have price below 17. All 16 cost 16. The following rules partition those words, in order.

| Terminal test | Words | Preassigned mark | Price there, at least |
|---|---:|---|---:|
| First stock at 443 | 4 | C24 | 11414/672 |
| Otherwise last at 454 or lower at 443 | 8 | B23 | 11406/672 |
| Remaining | 4 | A8 | 12423/672 |

Choose **one** of A8, B23, C24, E26 uniformly before each run. On the last setting keep the endpoints costing at least 17 and use no earlier tap. On the other settings keep only their assigned class and require the active price to reach 16.97. The joint rate of a certified loan and an assigned opening is exactly one quarter of the original opening probability, including all misses. This gives a comparison that also works without fixing the internal colour signs. It does not assign simultaneous prices to an unmonitored history.

**Control.** On P keep the original tag order and sites and accept terminal price 7 instead of 24. Now the **below** 31.98 answer at B2 reaches the endpoint. Even below 29.75 on separate trials, the joint probabilities are about 8.89 × 10⁻¹¹ and 3.97 × 10⁻¹¹ on the individual lines. The native B2 generator checks the spectral filters independently. Allow 10⁻¹⁴ absolute error per computed probability and .000101 × 10⁻⁵ amplitude error from the transfer norm and launch uncertainty. Both rates remain above 3.9 × 10⁻¹¹. No sampling precision at these rates is assumed. The control concerns B2 alone.

These are lower bounds on a witnessed peak for these openings. They leave the minimum peak over all release ages, tag survival during motion, preparation and reset costs, and an intrinsic rest or breakup energy open. They do not extend [OW-04](../row_04/SCOPE.md) to a persistent charged composite or settle OW-13 through OW-15.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.peak_credit"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_peak_credit"
~~~
