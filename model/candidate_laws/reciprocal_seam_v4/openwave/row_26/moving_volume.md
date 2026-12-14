# Do the seven clocks decide whether a region contracts?

**The selected order allows contraction, constant volume and expansion.** An additional report from those very journals rejects all three examples together. The report tests a placement they share. It gives no preference for a direction of volume change.

[Calculation](moving_volume.py) · [Rational bounds](moving_volume.json) · [Independent event checks](test_moving_volume.py)

## 2a · Which comparisons are held fixed?

Use the [seven histories](../slice202/ranges.md) of 86,526 commits and the home event of origin 1510014976. Retain all pairwise causal relations among those events. These are Level 202 records from release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The seven histories include receipts of many other reports. Treating the **originating events** of those reports as points in this chart requires additional comparisons, one tested below.

## 2b · Three flat descriptions of this limited history

Keep the [stationary fit](dimension_volume.md) except at N₂ and N₃. Supply a common initial slice, unit speed of light, unit proper time per local tick, and linear worldlines between records. In observer 0's inertial chart set C at the origin, B at (3727.270, 0, 0) and the two suppliers at (.530, −.645, ±z). At their own proper count n choose

    z(n) = z₀ + w n,       t(n) = γ n,       γ = √(1+w²).

Take w = −.04/13951, 0 or +.04/13951, with z₀ = .550, .530 or .510 respectively. Each interval has dt² − dz² = dn². The other receivers have t = n. Equal proper tick sizes therefore need not give simultaneous commits at equal indices.

For every distinct receiver pair let D be its recorded threshold. In both endpoint placements all distances lie strictly in (D−1+.0002, D−.0002), checked by integer squares. The same holds for the extra origin with D equal to the recorded arrival minus its fitted emission time 3000. All distances from a moving vertex to a fixed point are monotone in the vertex's positive z magnitude. Between moving vertices at **different** counts the distance is the sum of their magnitudes, always in [1.02,1.10]. Each timestamp correction lies in [0,13951w²/2], below .000000058 tick. Hence no difference crosses a causal threshold. The extra home is spacelike to all receiver homes, and the same-worldline order is strict. These checks cover the selected order through each receiver's full prefix.

Take straight faces joining C, B, N₂ and N₃ **on one slice t of C's frame**. Its volume in cubic light ticks is 3727.270 × .645 × (z₀ + wt/γ)/3. The seven prefixes end at counts 13952, 13951, 13951, 13951, 10238, 10237, 10239. The common fitted interval ends at **t = 10237**. Evaluating the moving positions there uses interpolation at proper time t/γ. The extra origin contributes one event only.

| Fit | Volume at 0 | Volume at 10237 | Change |
|---|---:|---:|---:|
| Inward | 440.749678 | 417.228629 | −5.3366% |
| Fixed | 424.722417 | 424.722417 | 0 |
| Outward | 408.695156 | 432.216204 | +5.7552% |

The receipt bounds the endpoints with 1 ≤ γ ≤ 1+w²/2 and outward rounding at 10⁻¹⁰. Even fixing the same initial z₀ = .530 for all three works by halving the two nonzero slopes. This is relative motion of boundary observers in a flat fit. It does not establish curvature, gravitational compression or a cosmological expansion.

## An independent report rejects the shared placement

Use [origin 1444937728](../slice202/ranges_limit.md) from the second third of the same panel, excluded from the fitted origin set. C, N₁ and B record arrivals at 5475, **5474** and 9201. This check uses only fixed vertices. Allow arbitrary emission time T and position r f with f a unit vector. Write B = L e and s = |r f − L e|. The source home is incomparable to C's home. Thus T < r, 5474 < T+r ≤ 5475 and T+s > 9200. So r > 2737 and s−r > 3725. As L = 3727.270,

    |f+e|² = [L−(s−r)] [2r+L+(s−r)]/(Lr)
           < 2(L−3725)(1/L + 1/2737) < .062².

For N₁ at u = (.530,.847,0) this gives f·u < −.530 + .062 = −.468. The path to N₁ has length at least r−f·u, so the report cannot have reached N₁ by 5474 when it had yet to reach C. This contradiction survives arbitrary changes to the two moving suppliers. Testing a larger history requires revisiting the common chart or its mapping of journal dependence to causal propagation before using it to infer a volume.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.moving_volume"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_moving_volume"
~~~
