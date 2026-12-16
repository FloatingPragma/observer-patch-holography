# Two electric patterns predict a third from sharp charge returns

**Holder 1370899719 returns .13063214 at write five on the held short wave.** Thirty probabilities on two other preparations predict this rate. The inferred electric coefficient divided by the measured exchange is .01178926 at both tested pitches. A changed price that couples neighbouring links gives a 30% drop at the shorter pitch. Another change leaves every calibration history untouched and misses the reserved reading.

[Rates and forecasts](scale_action.json) · [Calculation](scale_action.py) · [Independent checks](test_scale_action.py) · [Contact versus wait](../rest_reference/wait_meter.md)

## 2a · Recover signed gradients without a field label

Use entry 1235 of the [guide extract](../rest_reference/spatial_inputs.json), Level 202 r13952, seed 2026120202, shot 0, release 20261203-electric-seams-v1, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. These are simulated follow-ups after handoff. The receipt names sites 0…7. Start with one lower among vacancies and matching electric writes in thirds. Hold the exterior fixed within each preparation. Each holder counts continuing writes including waits. Use fresh copies with one terminal position question each, counting all attempts.

On link i let 2bᵢ be the increase of diagonal price from seat i to i+1. An active pair adds λ on both diagonals and −gᵢ off diagonal. The inverse assumes a common active diagonal λ and recovers each positive exchange separately. For unequal gᵢ the surcharge λ−gᵢ varies by link. All seats pay their own diagonal price even on waits. The registered [contact form](../../SPEC.md#the-local-comparison) has λ=gᵢ=π/4. The test with seven unequal exchanges and λ=.79 is a counterfactual check of the inverse.

* For each of seven isolated links measure the one-write hop probability pᵢ. On every three-seat subguide i,i+1,i+2 alternate the two links in registered order. Launch at an endpoint and ask for its return at the third contact counted from that endpoint's first active visit. The later endpoint starts with a sharp wait, so its stop is write four.
* Keep only the first two left returns and all six right returns in the inverse. For outer hop probability p, middle q and return R read the angle
  A=acos[((1−p)²+p²(1−q)−R)/(2(1−p)p√(1−q))].
  Write αᵢ for the left angle and βᵢ for the right, exchanging p and q.

Strip the mean phase on a pair. Its left stay amplitude is √(1−p) exp(iθ). As in the wait comparison assume short angles in (0,π), |θ|<π/2 and

    ω=acos(√(1−p) cos θ),  b=ω√(1−p) sin θ / sin ω,  g=ω√p / sin ω.
    h=2(b+θ),  u=b−θ.

The two return histories stay throughout or hop, stay and hop back. Their interference gives

    αᵢ = λ + hᵢ + uᵢ₊₁,       βᵢ = λ − hᵢ₊₁ − uᵢ.
    λ = (α₁+β₀+u₀−u₂)/2,     h₀ = α₀−λ−u₁,    hᵢ₊₁ = λ−βᵢ−uᵢ.

At fixed p the [derivative](../rest_reference/wait_meter.md) obeys 0 < db/dθ < 1. Thus h increases and |du/dh| < 1/2. Two solutions would have max-norm differences Δh ≤ 2Δu < Δh unless identical. Iterate from u=0 and check convergence. This eliminates the previous orientation bit. A test also recovers seven unequal exchanges. The decoder sees no fluxes or price constants.

## 2a · Predict the change with pitch

The measured transfer fixes a piecewise action on this sector. In each unit exposure use the real kinetic term i(ψ†ψ̇−ψ̇†ψ)/2 minus ψ†Hψ. Varying ψ† gives the gate exp(−iH), where H has the recovered adjacent price differences and active entries above. This representation leaves a scalar per exposure free.

For a lower at seat j, link readings are Eₗ=−3/2+d Xₗ+3[ℓ<j]. Check these separately by the electric records. The supplied settings have d=f+3/2=±1/2,±3/2 and

    B (balanced) = + − − + + − −
    I (insert)   = + − − + + − +
    U (uniform)  = + − + − + − +

Assume price EᵀCE with symmetric C, allowing an arbitrary fixed site bias. Moving right adds 3 to one link, hence b(X,d)=b₀+3d CX. Only now supply the flux standard. At d=1/2, I−B=2e₆, so [b(I)−b(B)]/3 measures the entire last column. If C depends only on link separation, reflection and translation give all entries. Subtract 1.5 CB from b(B) to get b₀. Keep the first inferred g and λ. This is sufficient to predict the full guide at **every** other setting, assuming these prices transfer unchanged. Launch at 4, alternate the complete even and odd matchings for five writes and ask 4 for its return. No temporal beat is used.

A separate check reads Y=[b(X,d)−b(X,−d)]/(6d). On interior links 1…4 take χ=X·Y/4 restricted to those four links. B and U are orthogonal there and satisfy Xₗ₋₁+Xₗ₊₁=2 cos(k) Xₗ at k=π/2 and π radians per link respectively. The pitch standard comes from signed electric patterns in link order. The two amplitudes give the same χ on each pitch.

| Price | χ at π/2 | χ at π | Predicted U, d=1.5 | Direct |
|---|---:|---:|---:|---:|
| Registered | .00925926 | .00925926 | .13063214 | .13063214 |
| Neighbours | .00925926 | .00648148 | .12782273 | .12782273 |
| Hidden | .00925926 | .01203704 | .13063214 | .13257458 |

The registered result recovers g=π/4, λ−g=0 and C=I/108 in the distance-only class. The other rows are sensitivity controls. Add .3/108 times the sum of neighbouring flux products, or times (E₁−E₂)(E₃−E₄), respectively. In the latter case the two factors on B and I are nonzero only at mutually exclusive lower positions 2 and 4. Thus **every** calibration motion is identical. U tests that ambiguity.

Even all twelve placements of the fields leave a freedom. Adding a positive multiple of H=(E₀+E₁)²+(E₁+E₄)²+(E₀−E₄)² changes every price by that multiple of 18. Indeed (E₀,−E₁,E₄) has two equal entries and one displaced by 3. This phase cancels within each sector. With one lower among vacancies, testing this term requires a different independent field pattern. [Moving a parked upper](scale_action_pair.md) tests H on the same family of field settings. At U, f=−1, the registered price gives zero hop covariance. The counterfactual addition H/108 gives −.00012907.

These are two finite spatial contrasts on a prepared guide. The calculation uses declared charge transport, exposure units and local action form. It establishes neither a physical momentum scale nor an intrinsic running interaction or an onset tied to a lightest charged excitation.

## Resolution

For ε=10⁻⁸ absolute per probability, fixed preparations and short branches, the angle formula costs below 15ε by differentiation on .499… .501 for both hop probabilities and .52…1.06 for angles. The tests enclose derivatives on |θ|≤.12, with the nominal solutions inside .08. At fixed p, |uₕ|<.09 and |bₕ|<.25. At fixed h, |uₚ|<.3 and |bₚ|<.15. Consequently Δh≤30ε+2(.09Δh+.3ε)<38ε, giving Δb<10ε, Δλ<19ε, Δθ<12ε and Δg<3ε. This keeps the inversion inside the box. Each measured χ and kernel entry costs below 7ε.

For a held pitch, Δb≤10ε+3(1.5+.5)·7·7ε=304ε. Removing a common midrange error leaves diagonal error ≤7·304ε. Add 22ε for active terms. The unitary integral bound over five writes and the projection probability bound give less than .00011 including the held rate error. These are precision requirements on simulated comparisons.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.scale_action` and run pytest on [the checks](test_scale_action.py).
