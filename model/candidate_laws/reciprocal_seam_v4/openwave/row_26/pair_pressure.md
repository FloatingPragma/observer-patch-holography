# Is there freedom to change the pressure at fixed local scores?

**The six local scores fix the longitudinal pressure, including both walls, under the balance, symmetry and locality conditions below.** The trace then follows without a separate trace assumption. This gives a conditional inference for all three-colour inputs on this guide.

[Local score theorem](pair_extension.md) · [Impulse and contacts](pair_ruler.md) · [Balance equations](stress_balance.md) · [All 729 colour columns](test_pair_pressure.py)

## 2a · What the observers compare

Use the supplied Level 4 follow-up on 288–291–290–481–483–480, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior fixed and subtract the common electric phase. Number holders 0 through 5. A turns 12 and 34, with 0 and 5 waiting. B turns 01, 23 and 45. Each holder counts one continuing record at either visit. On fresh copies stop before the chosen visit. Measure p = 1−2 Pr(same colour) with one uniformly shared choice of four bases per pair. For the second term in an interior score, apply its isolated active turn before comparing the other pair. No intermediate measurement is needed in a continuing run.

Write d for the active p at each site, zero on waits. Use the [determined scores](pair_extension.md) q, twice the adjacent p at either end and d plus twice the second reading at each interior. Define a signed momentum m = +q if the active neighbour is to the left and −q if to the right, extending the matching through the two ends for the signs of waits. Put x = q−d. On faces oriented to the right the solution for energy current J and momentum current K is

| Face | J | K |
|---|---:|---:|
| Active pair | 0 | −2p |
| Inactive pair with holders L,R | xᴸ−xᴿ | xᴸ+xᴿ |
| Outer wall | 0 | twice the end's d |

For the product launch **121131**, the same colour comparisons that determine q predict the following K, in order from left wall to right wall.

| Stop | Wall | 01 | 12 | 23 | 34 | 45 | Wall |
|---|---:|---:|---:|---:|---:|---:|---:|
| Before A | 0 | 3/2 | −1 | 1 | −1 | 3/2 | 0 |
| After A, before B | 1/2 | −1/2 | 15/8 | −3/4 | 15/8 | −1/2 | 1/2 |

These are inferred currents in score units. If every same-colour rate is within ε and the turn calibration is exact, p is within 2ε. Using the same d in q and x, x is within 4ε. Each inactive K is within 8ε, each active or wall K within 4ε.

## 1 · What makes this solution unique?

Take q as fixed at **both** origins. Allow arbitrary Hermitian observables on the six colour registers for m, J and K. Their rules repeat after two visits. Require the following for all inputs.

* No energy crosses a wall. The local equations are q′−q = J_left−J_right, m′−m = K_left−K_right and m+m′ = J_left+J_right. Prime means the next rule evaluated after the current turn. The last equation expresses symmetry of the centred stress in the chosen link and count units.
* Each m and each wall K reads zero on the all-1 blank. For each site, at least at one origin its momentum uses a neighbourhood containing its score support and missing at least one end. At each origin the two wall readings use disjoint end regions containing their respective end pairs. Interior K need no support bound.

The [exact check](test_pair_pressure.py) verifies the displayed solution under both layer orders, including waits. These identities are linear in the colour preparation, so they cover entangled colours and mixtures, including reduced preparations with outside spectators. Extra spectator observables are excluded.

**Energy.** The left boundary fixes J there. The q equation determines each successive J. Thus any two solutions agree on J.

**Momentum.** Fix a holder. Let D_A and D_B be its departures from the displayed m. Symmetry gives D_A = −A†D_B A and D_B = −B†D_A B, using A and B for the actual colour turns. Thus D_A commutes with F = BA and D_B with AB. Choose an origin and end excluded by the support assumption. Its D commutes with every one-site operator at that end.

Suppose D commutes with the entire algebra of an interval from that end through site i. Let j be the next site. Choose U equal to the corresponding two-visit unitary or its inverse so that in U = W V the **last** layer W crosses ij. V preserves the interval algebra. For any matrix X at i, D therefore commutes with V† Xᵢ V. Since D commutes with U it also commutes with

    U (V† Xᵢ V) U† = W Xᵢ W† = T Xᵢ T†,

where T is the turn on ij or its adjoint. The registered turn is (I+i Swap)/(1+i). For either sign, the normalized partial trace over i of the last expression is

    (Xⱼ + Tr(X) Iⱼ / 3) / 2.

Indeed the two mixed swap terms cancel under that trace. D acts as the identity on the interval tensored with an operator on the rest, so tracing the commutator gives commutation with Xⱼ/2 for every traceless X. This adds j to the interval. Starting at either end proves D is scalar. The blank fixes that scalar to zero and the one-visit relation fixes the other origin.

**Pressure.** With m fixed, the K equation makes the difference of two solutions the same operator on every face. Its two wall representatives have disjoint support. Hence it is scalar, and again the blank fixes it. Substitution now forces

    E = (q+q′)/2,    S = (K_left+K_right)/2,    E−S = 2d.

The [derivative of the ordered action with respect to fractional contact duration](stress_balance.md) is (π/2) Σ_active p = (π/8) Σ_sites (E−S). The result identifies a trace on the path.

## Controls and limits

Remove 12 from A as a connectivity control. The odd projector P on 01 now commutes with both layers. Add (P,−P,0,0,0,0) to m and 2P to K on face 01 at A. Reverse these additions at B. They obey the homogeneous balance and symmetry equations, vanish on the blank and leave both walls unchanged. The registered A breaks this ambiguity. On the unchanged path, relaxing disjoint wall support would allow adding the same total score to every K. Relaxing the local score premise gives the [wider ambiguity](pair_stress.md).

**2b · The remaining comparison.** To use this pressure in the gravity theorem, the response to a change of measured proper length or duration must implement these scores, the same symmetry in calibrated units and the required boundary conditions. The comparisons here identify neither that response nor the transverse stresses. The uniqueness proof assumes exact equations. The rate errors above concern evaluation of the selected rule.

From the repository root run

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_pair_pressure.py
~~~
