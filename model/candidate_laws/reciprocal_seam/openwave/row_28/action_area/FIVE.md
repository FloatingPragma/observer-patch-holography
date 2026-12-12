# Five readings on one loop rule out the local calibration

[A tighter enclosure](patch/FILTER.md) puts the widest estimate on faces 0 and 2 above the five-path floor. [The same comparison on faces 15 and 16](patch/README.md) fails even with only three paths. The earlier bounds below retain their original inputs.

The group at 1597151106 sends a balanced pulse around face 0. **Just five signed sums rounded to thousandths** give an upper bound of 1.381 on the local area estimate at widths 32 and 64. The same face requires at least 1.518 square light ticks per owner under the [five measured actions and local Maxwell assumptions](README.md). No clock in seconds is needed. This rules out assigning this particular optical reading to the proper area of its launch patch under those assumptions.

| Comparison after release | 4 | 8 | 12 | 16 | 20 |
|---|---:|---:|---:|---:|---:|
| Signed rim sum | −3.244 | −0.586 | 3.304 | −3.693 | 2.024 |

[Exact signal](../light_area/record.json) · [Same corners and phase readings](FACES.md) · [Certificate](five.py) · [Controls](test_five.py) · [Lean implication](Area.lean)

## The magnetic comparison needs only one unknown area

Keep the [five-path test](README.md) and put u = TZ, where T is the local light distance per comparison and Z the common positive action coefficient. The electric paths imply 3√3 u ≤ 7/27. Put one unit of flux on face 0 and return it on the other four in proportion to their inverse magnetic coefficients. Their inverse sum is 10/6. The total flux is zero as required. The cost is 6 + 6/10 = 33/5. This is the minimum over these compensations by weighted Cauchy–Schwarz. The cost is an implication of the measured coefficients and the diagonal action, without launching a lone net flux.

For proper area S₀ put a = S₀/(2T²). The contribution of face 0 alone needs at least T/(ZS₀) = 1/(2au). Hence

    1 ≤ (66/5) a u,    a ≥ 135√3/154 = 1.518356…

The [checked elimination](Area.lean) uses the conservative non-strict bound. The counterexample concerns the proposed identity of the optical filter and this a. It does not test the cosmological constant in SI units.

## Why finite precision suffices

Let x = cos φ lie in [1/2,1] and z = 1−x. The group reads the average of Yₜ = 18 z pₜ(x) with respect to a probability measure. The step gives p₋₁ = p₀ = 1 and pₜ₊₁ = 2x pₜ − pₜ₋₁. The [paired estimate](../light_area/PAIRED.md) divided by π is the average of

    f = z³ [69 binom(68,4) x⁶⁴ − 37 binom(36,4) x³²] / 8.

The rational certificate verifies f ≤ 3.064 + Σ wₜ Yₜ throughout this interval. In table order the weights in millionths are

    −6999424, −21883249, −24690654, −13419731, −3066080.

The degree-67 difference has nonnegative Bernstein coefficients on 16 subintervals after bisection. This uses integer arithmetic including at both endpoints. Averaging and allowing an absolute error of 0.001 per displayed sum costs at most 0.001 Σ|wₜ| before multiplication by π. With π < 22/7 the resulting upper bound is 966183581/700000000. The error budget is for the five normalized sums only. The launch, action coefficients and step used above are the exact simulated calibrations.

**Minimality on these five times.** The times and coefficients were selected retrospectively using linear programming on a grid, followed by an interval proof. Dropping any one of these readings admits a positive five-atom spectrum on the stated interval matching all four others within tolerance with area above 6. The [five explicit controls](five.py) use rational weights and rational z. They prove necessity within this list for an inference using just positivity, unit spectral mass, the support and retained readings. They need not be realizable as complete Reciprocal Seam charts. A different choice of times or further calibration could use fewer readings.

## A stronger two-face comparison

On the same paths in table order in the [action experiment](README.md), sum the measured costs with positive weights (6,5,5,2,2). The resulting total is 62/54. At each station the electric argument involves tr(GQ) ≥ 2√(det G det Q) = √det Q, since det G = 1/4 and Q is the weighted sum of the two-component flux outer products. The three measured determinants are 52, 85 and 52. Thus (√85 + 2√52)u ≤ 62/54. Use the unchanged opposite fluxes on faces 0 and 2. Their [harmonic mean H](FACES.md) requires 12 u H ≥ 1, so

    H ≥ 54(√85 + 2√52)/(12 × 62) = 1.715933…

This strengthens the equal-weight bound of 1.670192. The widest pair's enclosure 1.675855–2.048373 crosses the stronger threshold. Its lower endpoint alone cannot decide the comparison. No optimality of the positive path weights is claimed.

From RER run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.action_area.five
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/action_area
~~~
