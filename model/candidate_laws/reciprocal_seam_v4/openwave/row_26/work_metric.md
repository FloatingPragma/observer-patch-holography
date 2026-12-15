# A two-visit pressure reading and a test of metric work

**At 290, two preparations have identical one-visit pulse responses. Two visits give 1/6 and 1/4.** This difference measures the longitudinal pressure assigned by the [balance theorem](pair_pressure.md). Varying the proper duration or length in the simplest [scalar interpretation](pair_area.md) of the measured wave action predicts zero difference there, for every compatible field gain. A new held preparation also fails the ratio of total pressure to energy.

[Detector and action](work_metric.py) · [Calculated outcomes](work_metric.json) · [Controls and finite differences](test_work_metric.py) · [Impulse measurements](pair_ruler.md)

## 2a · What one pulse changes

Use 288–291–290–481–483–480 at Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups with equal-charge colours, common phase removed and exterior fixed. In index order A serves 12,34 and B serves 01,23,45. Every holder counts continuing records including waits. AB in the table means A first.

Use the [one-marker preparations](six_radii.md). The held alternating launch has marker amplitudes (+,−,−,+,+,−)/√6. Use all plus signs as a null. On fresh copies the selected holder applies the supplied local colour rotation exp(−iεX), where X exchanges colours 1 and 2 in their two-dimensional space. Leave colour 3 alone. Use ε = +π/4 or −π/4 and release without intermediate reads. At the stop the same holder reports X, the other five report colour. Score the sign only if all five report 1 and **score zero otherwise**. Subtract the mean at the negative setting from the positive one. Call this difference R.

| At 290 | R(A) | R(B) | R(AB) = R(BA) | Energy E | Pressure S |
|---|---:|---:|---:|---:|---:|
| Dephased | 1/6 | 1/6 | 1/6 | 1/2 | 1/6 |
| Outer | 1/6 | 1/6 | 1/4 | 7/12 | 1/4 |
| Middle | 1/4 | 1/6 | 1/6 | 7/12 | 1/6 |
| Inner | 1/6 | 1/3 | 1/6 | 2/3 | 1/6 |
| Even inner | 1/6 | 0 | 1/6 | 1/3 | 1/6 |
| Alternating | 0 | 1/3 | 1/3 | 2/3 | 1/3 |
| Uniform | 0 | 0 | 0 | 0 | 0 |

Absolute error below 1/48 on each signed mean separates the two-visit responses of dephased and outer. Omitting the five-holder condition gives −1/3 for both. The [replay](test_work_metric.py) keeps all 729 colour words, including the extra marker created by the rotation. It also checks a smaller angle and an independent spatial comparison using a common random choice of four colour bases. The preparation, axes, matched stops and final pooling are supplied. This experiment can consume the launch.

## 1 · Why the detector works

Write U for the one-marker propagator over the chosen visits. Before the pulse let u be the marker amplitudes. After propagation the all-1 amplitude is −i sin(ε) uᵢ and the marker amplitude at the holder is cos(ε) (Uu)ᵢ. The two-marker branch cannot enter this pair of answers. Thus the signed mean is −sin(2ε) Im[(Uρ)ᵢᵢ], with ρ the ensemble of marker outer products. The two-setting difference equals the derivative at zero. Alternatively measure X at launch and Y at the stop with the same terminal condition. The mean product is Im[(Uρ)ᵢᵢ], since summing the two signed initial projections gives the half anticommutator with X. The receipt includes this independent check.

For this paragraph A,B denote the matching permutations including fixed ends. Their turns are U_A = (I+iA)/(1+i) and likewise for B. Stationarity under each implies that ρ commutes with A,B, hence has uniform diagonal by transitivity. It is real since the two permutations generate reflections and shifts of the [preparation list](six_radii.md), which can interchange any pair. Put pᵢⱼ = 1/6−ρᵢⱼ, including pᵢᵢ=0. This is the odd probability, half the mean squared marker difference. Then

    R(A) = pᵢ,Ai,     R(B) = pᵢ,Bi,
    U_B U_A = (A+B)/2 − i(I−BA)/2,
    R(AB) = p_Ai,Bi = R(BA).

The last comparison spans the two neighbours at an interior site. At an end one neighbour is the holder. For the [local score](pair_extension.md) the inactive odd rate after the isolated active turn equals the average of the original inactive rate and the rate between the neighbours. This follows by conjugating the inactive projector with the half turn, whose imaginary commutator has zero mean on a real input. With the end rule q = twice the adjacent rate, the [centred stress](pair_pressure.md) averaged over the two visits is therefore

    Sᵢ = R(AB),    Eᵢ = R(A)+R(B)+R(AB),    Eᵢ−Sᵢ = R(A)+R(B).

This result uses stationarity through each layer and one marker. A sharp marker at 290 violates the spatial pressure formula. None of these pulse rotations is a deformation of a clock.

## 2b · Which metric response fails?

Test the static [scalar tube](pair_area.md) on these same waves. Keep the transverse areas and mass coefficient fixed. Let nᵢ and lᵢ be logarithmic changes in proper duration Nᵢ and length Lᵢ. On the reconstructed carrier zₜ = exp(−iπt/4)uₜ set φᵢ = zᵢ/rᵢ, allowing any compatible positive site gains. Vary the scalar action at fixed φ. Its kinetic, site spring and mass coefficients scale as exp(l−n), exp(n−l), exp(n+l), with geometric means on spatial links. Use one common action normalization. Let Tᵢ be the mean kinetic square including its coefficient, Wᵢ half the sum of the two incident spring squares with coefficients and Mᵢ the weighted mass square. Average full sweeps. Then

    −∂I/∂nᵢ = (Tᵢ + Wᵢ + Mᵢ)/2,    ∂I/∂lᵢ = (Tᵢ + Wᵢ − Mᵢ)/2.

Set g = 1/√2 and v = 2(1−g). On each stationary arm, the one-turn recurrence gives Tᵢ = v/6 + g [R(A)+R(B)]. In any arm contrast Δ, the diagonal terms in W and M cancel since all marker positions have probability 1/6. The coefficient of each spatial cross term contains the factor g rᵢrⱼ, cancelling both inverse gains. Hence

    Δ(−∂I/∂nᵢ) = Δ(∂I/∂lᵢ) = g Δ[R(A)+R(B)].

At 290 the outer change needs +1/12 in both E and S where both derivatives give zero. The inner change needs +1/6 in E and zero in S where the two derivatives are identical. No common multiplier or preparation-independent offset repairs this. The outer null persists for any static perturbation restricted to reweighting that site's temporal and mass terms and its two incident springs. The missing comparison is the correlation **between** the neighbours. Changing the local temporal stencil to include two visits can access it.

### Can we recover the missing signal by keeping every second visit?

Suppose the original action is I(x,y,λ), with x the retained fields, y the intermediate fields and λ a variation of the geometric coefficients. Keep the same boundary terms, action units and retained fields. On any differentiable branch satisfying ∂ᵧI = 0, exact elimination gives

    d I(x,y(x,λ),λ)/dλ = ∂λ I + (∂ᵧI) dy/dλ = ∂λ I.

Thus eliminating visits preserves the first variation, including the outer null. This concerns classical stationary elimination. Integrating out fluctuations, changing the retained variables with λ or adding a boundary variation would require a separate calculation.

In fact the measured recurrence zₜ₊₁+zₜ₋₁ = M zₜ has M = g(2I−D) with a zero mode, the alternating launch below. Solving for a discarded field by inverting M is generally impossible. The [check](test_work_metric.py) fixes its null component and uses a variation M + λP with P the outer product of the difference on 12, which annihilates that mode. The squared recurrence has coefficient M²−2I. Its 13 entry acquires derivative −g, yet the intermediate action derivative is p₁₂, equal to 1/6 on dephased and outer and 1/4 on middle. Assigning a fresh unit kinetic weight to the squared recurrence would change the action.

A useful test on matched impulses would measure the two-visit forward plus backward coefficient C₂ under an independent strain. With unchanged phase and field conventions, static one-step propagation predicts δC₂ = M δM + δM M. A discrepancy would challenge that propagation model. It would still leave the action normalization to determine.

A **genuine extra term** c Re[conj(z₂,ₜ) z₂,ₜ₊₂] per starting visit, zero at reference, has a directly testable coefficient requirement. The outer-minus-dephased change in this product is −1/24 at 290 by the pulse identity above, also checked at all seven possible starting counts in the impulse record. If this term alone supplies the missing +1/12 in both components, then **∂c/∂n₂ = +2 and ∂c/∂l₂ = −2** in score units. The opposite signs come from the two definitions of work. These values are targets for an independent measurement. Inserting them by construction would not establish a metric response.

### Held ratio without a dephased subtraction

For the alternating launch U_A u = u, U_B u = −iu and zₜ₊₂ = −zₜ. Every holder has E = 2/3 and S = 1/3. In the scalar action ΣT = 2. The spatial and mass sum Σ(W+M) also equals 2 because the path Laplacian D has Du = 2u and v+2g=2. For any compatible gains,

    ΣM = v + (g/6) Σᵢ (Dr)ᵢ/rᵢ ≤ v.

Each edge contributes 2−rᵢ/rⱼ−rⱼ/rᵢ ≤ 0. Thus for the unshifted scalar response the total strain derivative divided by the total negative lapse derivative is at least **1/√2**. The two-visit reading requires **1/2**. The checks differentiate both geometric coefficients independently at each site on three compatible tubes, using the recorded impulse matrices through count eight.

This excludes the specified scalar coupling as the common work law for this stress. It leaves open a different action, additional fields or a different metric dependence. The detector supplies an independent measurement of the path source. Establishing that a calibrated change of geometry couples to it is still required for the gravitational inference.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.work_metric"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_metric"
~~~
