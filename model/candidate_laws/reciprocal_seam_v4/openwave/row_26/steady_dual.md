# Recurring face changes at fixed determinant

**The four face readings can change in opposite directions at fixed proposed volume, fixed mean wall pressure and fixed total score.** Both visits give the same readings on every sweep. The total area of the proposed dual octahedron has zero first derivative and a positive second derivative. There is no first-order scalar area deficit in this comparison.

[Exact rates and root intervals](steady_dual.json) · [Calculation](steady_dual.py) · [Independent checks](test_steady_dual.py) · [Face convention](dual_face.md)

## 2a · One record at either visit

Use the [Level 4 guide](six_radii.md) of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Holders 288, 291, 290, 481, 483, 480 are sites 0 through 5. Keep the exterior and parked lowers fixed. A serves 12,34 and B serves 01,23,45. Count continuing records including waits. These are simulated follow-ups with supplied sweep-mode mixtures. Use fresh copies, no earlier probe and one common terminal colour basis. Retain all outcomes.

For each reported name write xᵢ for its three-entry indicator. On every trial set zᵢ=(xᵢ−x₅₋ᵢ)/2 for i=0,1,2. Form Gᵢⱼ by averaging zᵢ·zⱼ over trials. Each face f picks one holder from every mirror pair. Let σᵢ be +1 for the first member and −1 for the other. Opposite faces give the same readings. Separately sum the three equal-name frequencies within the face. The [determinant probability](three_balance.md) is

    d_f = 1 − (4/3) Σ eᵢⱼ = 1 − (2/3) σᵀGσ.

Indeed the signed sum of the three z vectors is the face's colour count minus (1,1,1), since each colour occurs twice. Its squared norm is twice the number of equal pairs there. This relation uses the same names for both quantities. The tests also project directly onto the corresponding determinant product.

## 1 · A source that repeats after BA

Start at the [balanced singlet](mirror_sector.md) ρ★=(I+12Z)/17. The [five sweep modes](held_pressure.md) of F=BA are distinct. An operator commuting with F is specified by the five readings (trace, o, m, i, d), where o,m,i are odd rates on 01,12,23 and d=d₀₁₂. The construction inverts the exact five-column trace table for two Hermitian directions.

| Direction | Trace | o | m | i | d |
|---|---:|---:|---:|---:|---:|
| Y | 0 | 0 | 3/32 | −3/16 | 1 |
| W | 0 | 0 | −1/2 | 1 | 0 |

Supply the mixture ρ★+tY+uW by preparing a sweep mode with the corresponding eigenvalue as probability, leaving the label unread. Both directions commute with F. On |t|≤1/80 and |u|≤1/1000 the perturbation norm is at most 4|t|+3|u|<1/17 because tr Y²=6435/512 and tr W²=18307/2450. The mixtures are positive. As in the [visit comparison](action_second.md), the preparation after A is the transpose in a real orthonormal basis. All common-name frequencies agree at the two stops. The tests explicitly propagate both visits.

In both directions the [mean wall pressure](steady_source.md) o stays at 9/17. Since 2δm+δi=0 the conserved score 10o+4m+2i stays 156/17 and the sum of exchange prices (π/2)(2o+2m+i) stays 3π/2. The individual visit prices and interior site means can change. In contrast, demanding *all three* adjacent means fixed leaves just the direction X of the held-pressure test. Its measured δ tr G is −1/10. At G★=gI, g=8/17, that changes det G by −g²/10 per unit dial. It cannot give a nonzero fixed-determinant tangent under all three constraints.

## The exact volume control

The name comparison gives G=gI+tH+uJ, where

    64H  = [ −3  −3 −39 ]       140J = [  19 −13 −41 ]
           [ −3   6  −6 ]              [ −13  42   6 ]
           [−39  −6  −3 ]              [ −41   6  35 ].

Choose u(t) so that det G=g³. Both the proposed direct and dual volumes are then fixed. This is an imposed condition on the measured Gram matrix. It requires no use of the entropy slope. The exact cubic is in the receipt. Throughout the box the leading principal minors are positive and ∂ᵤ det G exceeds .149. At u=0, H is traceless and nonzero, so det G<g³ for t≠0. At u=.001 the excess exceeds .0001. The tests bound these polynomials by subtracting every nonconstant monomial's maximum absolute contribution from the constant term. There is exactly one root in this interval, with u(0)=u′(0)=0.

| t | u(t), rounded | d₀₁₂ | d₀₁₃ | d₀₂₄ | d₀₃₄ |
|---|---:|---:|---:|---:|---:|
| −1/80 | .0001851973 | .046324 | .069638 | .050986 | .068008 |
| 0 | 0 | .058824 | .058824 | .058824 | .058824 |
| +1/80 | .0001915790 | .071324 | .047758 | .066610 | .049251 |
| Derivative at zero | 0 | 1 | −7/8 | 5/8 | −3/4 |

The receipt brackets each nonzero setting's root to within 10⁻¹⁵ and gives the induced rate intervals. This bounds calculation error only. Absolute error .001 per equal-name frequency costs at most .004 per face and arm, sufficient to separate all four contrasts. Verifying the fixed determinant experimentally also needs bounds on the full Gram measurement and preparation.

## 2b · Face changes versus a scalar area change

Under the proposed inverse metric the triangle area satisfies A_f²=3(1−d_f)/(8 det G). The tests compute it from two side vectors after clearing the positive denominator. At the reference A★=√3/(2g), so A_f′/A★=−d_f′/(4g). For each of the four flat divisions the logical entropy slope is ln(8)d_f′. A common gain 8g² ln(8)/√3 therefore converts the proposed face slopes into the opposite logical entropy slopes. This is a conditional identity tied to the shared name statistic. It supplies no independent ordinary area calibration.

For the entire proposed boundary A=2Σ A_f the first derivative vanishes because Σd_f′=0. The second derivative of log det G gives tr G″=tr(H²)/g. Summing the four sign vectors' outer products yields 4I. Differentiating the same four square roots gives

    A″/A = [(2/3) tr(H²) − Σ(d_f′)²/16] / (4g²) = 103173/262144.

The positive value describes a change of shape near the regular reference. The records establish neither a proper rest volume nor identification of these four triple entropies with the entropy of one spatial ball. A physical interpretation still needs independent geometry and a regional stress calibration.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.steady_dual"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_steady_dual"
~~~
