# Can a moving group give a lower sign reading than every independent split at the same momentum?

**Yes for the lower branch at nonzero two-site momentum on the infinite alternating path.** This is a dimensionless conserved reading. No calibration to physical work has been established. Measure the odd signs of local exchanges on separate copies. The same positive sum of these readings survives every complete period. It bounds the price of asymptotically separated fragments, even when their internal modes are unknown. Its construction uses no eigenphase of the period.

[Breakup proof](BOUND.md) · [Lean checks](Price.lean) · [Local comparison](study.py) · [Finite matrix check](bound.py) · [Results](result.json) · [Tests](test_price.py) · [Coherent ties](../ties/README.md) · [Exact string modes](../strings/README.md)

At a sign reversal from one two-site cell to the next, K = π, the readings are

| Ordered tags | Exact price | Lower bound for any split | Guaranteed margin |
|---:|---:|---:|---:|
| 1 | 4 | No split | |
| 2 | 2 | 2.34314575 | 0.34314575 |
| 3 | 4/3 | 1.52786404 | 0.19453071 |
| 9 | 4/9 | 0.46887112 | 0.02442668 |

The right column rounds down. A reading at one momentum needs exact momentum selection or a packet bound. A finite signal prepared at one address has many momenta.

## The comparison

Use an even periodic path of at least four sites for the conservation test and the infinite path for the separation theorem. Start with vacancies and neutral singles. Tags may be passive spectators with preserved order. A charged implementation would have to preserve the same phases and conditional exchanges with its link records. No double, extra field phase, random scheduling or measured route occurs here. This is a supplied repeated experiment outside the single-pass archive.

The observers name each pair by its first address j. They count complete matched visits, first on even pairs and then on odd pairs. S_j exchanges a vacancy and a single. It fixes two vacancies and any two singles. Use the coherent half visit T_j = (I+iS_j)/(1+i). On a triple put a = S_j, b = S_{j+1}. Just before an even layer define

    D_j^± = 3I − a − b − aba ± i(ab−ba)
    Q_even = Σ_even j D_j^+      Q_odd = Σ_odd j D_j^−
    Q = (Q_even+Q_odd)/2.

On each triple starting even, the first two holders measure the sign of a. On a fresh copy they apply T_j and the last two holders measure the sign of b. Add twice the first minus probability to four times the second. This gives the mean of

    D_j^+ = (I−a) + 2 T_j†(I−b)T_j.

For odd starts reflect the test, beginning with the right bond b. Since aba = bab this gives D_j^− = (I−b) + 2 T_{j+1}†(I−a)T_{j+1}. The minus port requires interference between idle and the full exchange, returning any apparatus mark. A blocked comparison on equal occupations gives zero, one sharp tag on that pair gives 1/2, and an antisymmetric alternative gives one. No simultaneous measurement of overlapping triples is assumed.

Each density lies between 0 and 6. Vacuum costs zero. One sharp tag costs 3, independent of its address. Alternating sharp occupancy costs the number of sites. These fix the scale and show extensivity. A uniform coherent single on the ring costs zero with the same tag count as the sharp single. These are dimensionless sign readings. Either stagger is conserved separately. Reflection symmetry selects the equal mean within their normalized linear combinations. An identification with transferable work, an absolute energy scale or a rest mass requires another calibration.

## Why the sum survives

A conditional swap is a self-adjoint involution. On three sites aba = bab. Both words reverse the occupancy pattern and preserve tag order. This verifies the relation even if the two occupied tags are distinct. Disjoint gates commute. Expanding the local sign test gives the displayed D_j^+.

Let A apply all even T, B all odd T. For even j, T_j D_j^+ T_j† = 3I−a−2b. The layer also acts at the **third** site. With a′ = S_{j+2} its gate changes the last expression to

    A D_j^+ A† = 3I−a−b−a′ba′−i(a′b−ba′)
               = D_{j+1}^+ + a′−a.

The last differences sum to zero. The odd layer repeats the shift by one. Thus BA commutes with Q_even. Reflecting about the midpoint of an even pair gives Q_odd, with the same layer order. The result extends to the infinite path on finitely many tags because exterior densities vanish on vacancies. A truncated path with open ends needs its own boundary terms. In particular this proof does not cover the [ten-site delivery](../tie_code/README.md) with one sharp vacancy.

The [open-path proof](../../openwave/calibration/INVARIANT.md) supplies both end terms for the averaged price and maps every fixed priority sequence to alternating visits. A [finite detector bound](../../openwave/calibration/TRIO.md) applies the independent-fragment inequality on three neutral uppers.

## Price on the exact modes

Use the [mode convention](../strings/study.py) with n tags, H = −n/2+it and h_j = H+j. Successive steps to the right of the jth tag multiply its ordered amplitude by (h_j−1−i)/h_j from an even site and (h_j−1)/(h_j−i) from an odd site. These ratios refer to allowed positions. For a triple whose first occupied tag has index j put u = h_j−i on an even start and u = h_j on an odd start.

The following table gives the amplitude of the density applied to the mode divided by the original amplitude. For example, on even 100 the row is twice the initial amplitude minus (1+i) times the 010 amplitude minus (1−i) times the 001 amplitude. The [symbolic check](test_price.py) substitutes the two ratios in every occupancy pattern, clearing common factors. At isolated singular values use continuity of the normalized mode.

| Occupancy | Ratio |
|---|---:|
| 000 or 111 | 0 |
| 100 | 2/u |
| 010 | 2/u − 2/(u−1) |
| 001 | −2/(u−1) |
| 110 | 2/(u+1) |
| 011 | −2/(u−1) |
| 101 | 0 |

Each multi-tag row is the sum of the single-position rows with u advanced by one for each later occupied position. In the sum over one stagger a tag enters once in the middle, or once on each end. Either way it contributes 2/u − 2/(u−1). These telescope in tag order, giving **sharp** prices

    q_even = 2n / [(t−1)²+n²/4]       q_odd = 2n / [t²+n²/4].

The two-site translation multiplier is Z = H(H−i)/[(H+n)(H+n−i)] = exp(iK). Its real sign can be checked by comparing neighboring translated copies with their route marks erased. Set c = |cos(K/2)| and r = √(n²+sin²(K/2)). Eliminating t gives the lower and upper mean prices

    4r(r ∓ n c) / [n(n²+1)].

Indeed with λ = t−1/2 and d = (n²+1)/4 the denominator of Z is d−λ²+i nλ. Thus |λ−d/λ| = n|cot(K/2)|. The identity with cotangent assumes K ≠ 0 modulo 2π. At K = 0 take the limits |λ| → ∞ and λ → 0. Choosing |λ| ≥ √d gives the lower price. The two coincide at K = π. The [separation proof](BOUND.md) gives a strictly positive margin for this lower branch whenever K ≠ 0 modulo 2π. The compact mode t = 1/2 lies on the upper branch at K = 0 and receives no such conclusion.

## Scope and replay

The [Lean checks](Price.lean) establish the local density formula, the effect of the adjacent gate and the strict scalar price margin under the stated algebraic hypotheses. The ordered-position argument and the passage to independent fragments are given in [the proof](BOUND.md).

The finite checks cover every occupation and all coherent inputs on binary rings of 4, 6 and 8 sites, plus two passive labels on 4. Reversing the layer order while keeping the same reader changes the price on 6 and 8 sites. The binary 4-site control cannot detect that reversal. The line test checks both ends of all support windows of lengths 2, 4, 6 and 8 at full matrix level. The mode check uses fresh path amplitudes including t = 0 and 1. None of these comparisons identifies a particle, derives an alternating schedule on a sphere or changes an OpenWave grade.

Run from the research repository root.

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_price
    .venv/bin/python -B -W error -m "$m.study"
    .venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_price"
    (cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/research/tie_price/Price.lean)
