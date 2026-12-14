# One action for all six local score readings

**One simultaneous variation of the sweep gives the six local readings of one conserved total.** The mean of the readings before and after a visit has a special property. Of all common weightings of those two readings, only the equal weighting gives reciprocal mixed responses on every time-reversal invariant input. This tests the choice of where to centre a measurement. The same derivatives still allow two finite prescriptions that give observer 291 different answers.

[Calculation](patch_action.py) · [Receipt](patch_action.json) · [Permutation and detector checks](test_patch_action.py) · [Single-holder derivation](holder_action.md)

## 2a · Comparisons on the guide

Use the [six-holder preparation](six_radii.md) on release `20261203-electric-seams-v1`, Level 4 seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. This is a calculated follow-up with fixed exterior, equal-charge colours and the common electric contribution subtracted. Number 288–291–290–481–483–480 from 0. A serves 12 and 34, then B serves 01,23,45. Holders count continuing records including waits.

On fresh copies a pair using a shared random choice of the four colour bases reads an odd probability p = 1 − 2 Pr(equal). The [one-visit comparison](one_visit.md) gives the stationary profile. For general inputs use separate terminal comparisons, including the [three stops](test_three_stops.py). Write P = (I−swap)/2 for the operator with expectation p. At the A origin, q is twice the adjacent P at each end. At an interior holder it is the active P plus twice the idle P read after just the active turn on that triple. Write q′ for the analogous B-origin score pulled back through A.

## 1 · A single variation and the local continuity equation

Use the [double pass](action_probe.md) with factors Sₐⱼ + iz I, a the auxiliary index. The forward pass goes from 0 to 5 and the return reverses that order. At the endpoint z in increasing address order is (1,0,1,0,1,0) forward and (0,1,0,1,0,1) on return. Trace out a, divide by the common-colour scalar and take the unitary polar factor U. At zero variation U = F = BA.

Give all six holders independent real settings w and use one weight θ between 0 and 1. On each pair L,R = 01,23,45 add

    x = θ w_L + (1−θ) w_R     to both forward arguments,
    y = (1−θ) w_L + θ w_R     to both return arguments.

At L = 2,4 also add w_(L−1) − w_(L+1) to the forward argument at L alone. These two corrections account for the sharing of active links. To see why, set d = (0,P₁₂,P₁₂,P₃₄,P₃₄,0). The [balance identity](stress_balance.md) gives

    q′_L = q_R + d_L − d_R,       q′_R = q_L + d_R − d_L.

Thus q′−q is the incoming minus outgoing current, with rightward current (q_L−d_L)−(q_R−d_R) on each such pair and zero on the active links. By the single-holder derivative the uncorrected contribution is x q_L + y q′_L. The desired weighted score on the pair exceeds this by the signed term w_R(d_R−d_L). Summing these terms gives exactly the two corrections above, since each individual forward derivative there is d_L. Their coefficients are forced if corrections are restricted to these two independent active derivatives. Consequently at w = 0,

    G_j = i U† ∂ⱼU = θ q_j + (1−θ) q′_j,
    Σ G_j = Q = Σ q_j = F† Q F.

The test checks the derivatives after common-colour normalization on all 720 permutation coefficients, before specializing to the 729 colour words. The endpoint variations are tangent to the unitary group, so taking the polar factor preserves them. At θ = 1/2 this gives energy E. The signed half difference of the two endpoint weightings gives flux, with positive sign at even addresses. Pressure is E−2d.

Uniform w_j = t restores the entire original path u = 1/2 + t from identity at t = −1/2 to F at t = 0. It retains the [positive integrated generator](stationary_action.md). For any smooth path in the regular region the action can be written

    ∫ [i ψ† ∂ₛψ − ψ† H ψ] ds,      H = i (∂ₛU) U† = U (Σ ẇ_j G_j) U†.

Varying ψ† gives transport U(s) U(start)†. Here s labels the interpolation. Positivity on the uniform path makes no assertion about arbitrary signed directions.

### A regular finite neighbourhood

Factor S+izI = S(I+izS). Moving the bare swaps through the product cancels the round trip. The middle ten turns R(z) = (I+izS)/(1+iz) now act on 01,12,23,34,45,45,34,23,12,01 in time order, with forward arguments at 1 through 5 then return arguments at 5 through 1. Call their unitary product V. The two remaining turns couple a to 0, with arguments l = 1+x and r = y from pair 01. Expanding those two factors and taking the auxiliary trace gives, up to a nonzero scalar,

    M = [3+i(l+r)] V − lr (I₀ ⊗ tr₀ V).

Throughout max |w_j| ≤ 1/2, |lr| ≤ 3/4. The unnormalized partial trace has norm at most three. Thus the least singular value of M is at least 3−3|lr| ≥ 3/4. Its common-colour eigenvalue is nonzero too. Normalization and the polar factor are real analytic here.

### A test that distinguishes where to centre a reading

For two constant profiles f,g let G_f = Σ f_j G_j. Commuting ordinary mixed derivatives of U gives the exact operator identity

    ∂_f G_g − ∂_g G_f = i [G_f,G_g].

The commutator compensates the curl in operator transport. At fixed input ρ the ordinary scalar curl is the expectation of the right side. At the origin the antiunitary Θ given by complex conjugation followed by A† exchanges q and q′, as checked on permutation coefficients. Its square is identity. On Θ-invariant inputs, including the real A-stationary marker preparations, the scalar curl changes sign under θ ↦ 1−θ. It is at most quadratic in θ, hence proportional to 2θ−1.

Use the first two [regional count profiles](six_radii.md), f = (0,0,18,18,0,0) and g = (0,21,45,45,21,0). Multiplication on the six marker words gives

| Preparation | Scalar curl at the origin |
|---|---:|
| Outer | 126(2θ−1) |
| Middle | −126(2θ−1) |
| Inner, even inner or dephased | 0 |

These preparations have identical first derivatives across θ on each arm. The outer or middle comparison forces θ = 1/2 **if** reciprocal scalar derivatives are required. Inner alone cannot select it. The centred commutator remains nonzero as an operator. This proves reciprocity at the origin on the stated class only. It does not establish a scalar potential throughout the neighbourhood.

## 2a · A finite control for what the derivatives leave free

For a second prescription move the difference y − w₂ from return argument 0 onto return argument 1, where y is the return increment of pair 01. The two individual return derivatives there are both A†P₀₁A. This cut preserves every first derivative at the endpoint **and the entire uniform interpolation**. The same regularity bound holds with r = w₂.

Use w = (−1,−1,0,0,0,0). The straight path to it remains regular since |lr| ≤ 1/4. At this setting l = 0 in the original and r = 0 in the cut, so both operations reduce to physical turns V. Start a sharp colour-2 marker at 288 among colour 1. Apply inverse 01 then 34,45,23. In the cut prescription add a final inverse 01. An inverse takes three ordinary half turns. Pad the original with three holds to align nine supplied slots. On fresh copies, **291 sees colour 2 with probability 1/2 in the original and 1 in the cut**. Errors below 1/4 per frequency distinguish the predictions.

## 2b · Scope for gravity

The six comparisons now come from one smooth variation with the correct uniform action and local continuity. Which variation a clock or a range comparison actually implements remains open. The finite controls are supplied apparatus. Connecting this longitudinal response to the same stress in the shared 3+1D reconstruction still requires an independent correspondence between those settings and the observers' geometric records.

Run from the repository root.

~~~sh
mod=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$mod.patch_action"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_26/test_patch_action.py
~~~
