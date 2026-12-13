# One end return determines the sign relative to exchange

**On the −1, −2 preparation alone, holder 0 separates all ten signed alternatives left by holder 40.** For positive exchange g and 0 < w < π/2 on this preparation, the electric coefficient χ lies between .00925858 and .00926004. Simultaneously reversing g and χ gives identical sharp probabilities.

[Records and intervals](end_sign.json) · [Reader](end_sign.py) · [Direct checks](test_end_sign.py) · [Path and return formulas](STAGGERED.md)

Use three existing [simulated banks](staggered.json) on the Level 1 path with the same exterior and reciprocal writes. On fresh copies holder 40 starts the lower and tests for its return at counts 6 and 12. On the third copy holder 0 starts it at the left end and asks the same question at count 12. Each sweep takes six continuing counts including waits. No readout intervenes. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` supplies the wiring and priorities.

This differs from [two home readings](one_calibration.md), which use a short contact angle on both electrical preparations and leave the sign open. The [two-background comparison](alias_transfer.py) matches a common exchange across preparations. Here the other background plays no role. We require the same local contact law at the end, with the ordinary missing contact and no independent end phase.

## The ten alternatives

Write d = 3χ, D = |d|, σ = sign d and w² = g² + D²/4. The [two home returns](STAGGERED.md#from-sharp-returns-to-the-transfer-rule) determine the crossing probability p and a folded angle β from cos(2b), where b = 2(D+t) and t is the unsigned active phase. At fixed p, with A = 1−p,

    w = acos(√A cos t),    g = √p w/sin w,    D = 2√A sin t w/sin w.

The [inversion](alias_transfer.py) increases t from zero to π/2. Both w and D increase, so b runs once from zero to π(1+2√A), excluding the upper endpoint. At these readings the five possibilities are β, π−β, π+β, 2π−β and 2π+β. Each admits both signs.

The end holder misses one contact. The [two-sweep end probability](STAGGERED.md#what-the-end-observer-contributes) is

    z = A² + p²A − 2p A^(3/2) cos[g + 3σ(b+D)/2].

Indeed the angle is 2σb plus the missing-contact correction g + σ(D/2−t). The exchange contribution retains its sign when the electric slope alone reverses.

| b | Negative d | Positive d |
|---|---:|---:|
| β | .084690 | **.173249** |
| π−β | .227399 | .066371 |
| π+β | .126235 | .146901 |
| 2π−β | .342767 | .059957 |
| 2π+β | .228920 | .137460 |

The table gives central predictions. Holder 0 reads .17324836 to .17324888. Every other interval misses by more than .026. Direct propagation with the registered coefficients fits all three banks. Changing just the end bank to each alternative's prediction selects that alternative.

## Precision and scope

Use the [simultaneous binary allowance](GUIDE.md#precision-and-scope) of 2.594 × 10⁻⁷ rounded up, with 2⁴⁶ simulated trials per bank. The receipt uses the unrounded allowance. Over each rectangle of p and b use the bounds on g and D from the same inversion. At fixed t, D decreases with p since the derivative of x w/sin w for x = √A is (w−sin w cos w)/sin³w > 0. Thus increasing p at fixed b increases t and g and decreases D. At fixed p both g and D increase with b.

The absolute derivatives of z with respect to p and its cosine argument separately are bounded by 10 and 2 by the triangle inequality. With Δ denoting interval half-widths, add 10Δp + 2Δg + 3(Δb+ΔD) and 10⁻¹⁰ for rounding on each side. These numerical bounds and sign inference apply on the specified contact branch. They give no absolute price per lower.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
python -B -W error -m "$p.end_sign" --mounted
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_end_sign"
~~~
