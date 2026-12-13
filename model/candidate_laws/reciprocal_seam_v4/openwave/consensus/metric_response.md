# Can holder 16 predict how one visit responds to the duration of the other?

**Two local frequencies suffice on three specified stationary branches.** On the two hidden preparations of the [local history comparison](local_duration.md#two-distinguishing-preparations) the adjacent colour tables coincide at every undisturbed count. So do both first derivatives of phase cost. Yet the inferred change of odd probability on one contact per unit change of the other's duration is **±π/28**, with opposite signs. An independent comparison at three counts tests the sign at registered durations. Turning this into a prediction about the spacetime metric requires a further identification of the measured source.

[Calculation](metric_response.py) · [Record](metric_response.json) · [Independent derivative checks](test_metric_response.py)

## What the observers compare

Use the same simulated Level 1 follow-up. Hold a lower at 3, with fixed exterior and a colour each on 0–16–12. Count continuing local records from release, including waits. A visits 16–12, B then visits 0–16. Supply uniform mixtures within the symmetric, low and high [sweep branches](duration_source.md#what-the-action-predicts-independently-of-entropy) with respective weights S,L,H. These mixtures are stationary at sweep boundaries. The alternating triple is excluded. Use fresh copies for each question.

At 16 take the [one-count colour repeat r and two-count binary agreement L₂](local_duration.md#what-the-three-holders-compare). Both begin at release. The second keeps the two alternatives within a negative answer coherent. Form

    p = 3 − 4r,           c = (24 L₂ − 16 − p)/28.

Test c on new copies. Compare the odd sign of A at launch with that of B just before its visit at count 1 or 3. Supply coherent control, aligned route phases, a quarter turn and a common terminal reader. On one arm put an odd query at the earlier time and on the other at the later time. Return only a common yes flag to the interference ports, with all other outcomes counted as failures. No intermediate time label may remain. In terms of odd projectors X,Y on A,B, visit gates U_A,U_B and F = U_B U_A, let V = U_A Fⁿ, n = 0 or 1. The two success operators are

    (Y V ∓ i V X)/2.

The plus-minus probability difference per attempt is Im ⟨V† Y V X⟩. The sum is p. The prediction is c at count 1 and 5c/4 at count 3. Copying which arm recorded yes makes both ports equally likely. These are simulated comparisons with supplied apparatus, with no measurement of route construction time.

| Preparation | L₂ | Count 1 difference | Count 3 difference | Count 3 with mark |
|---|---:|---:|---:|---:|
| Reference | .679487 | 0 | 0 | 0 |
| Hidden plus | .715946 | 1/32 | 5/128 | 0 |
| Hidden minus | .643029 | −1/32 | −5/128 | 0 |

For row signs s = 0,1,−1 respectively the weights are S = 5/13 − s/12 and L,H = 4/13 + s(1 ± √7)/24. All have p = 4/13. The replay verifies equality with the earlier preparations. Each adjacent pair gives six even weights (1−p)/6 and three odd weights p/3 by common colour symmetry. The contact preserves its own odd response. Sweep stationarity therefore makes both adjacent tables identical across these preparations at every undisturbed stop. The outer pair need not agree.

## Why the local test works

Let M = L+H, J = L−H. The [stationary first derivatives](duration_source.md) give p = (M−J/√7)/2 on either link. On the mixed doublets the three swaps sum to zero, so outer odd weight is z = 3M/2−2p. Stationarity and the [binary agreement identity](local_duration.md#why-the-inversion-works) then give 24 L₂ = 16−6p+7z. Thus c = 3J/(8√7). Including alternating weight d adds −9d to 24 L₂ expressed as 16+p+21J/(2√7). The alternating ray alone would give a spurious response using the two frequencies. The previous three-count agreement can check this exclusion.

For the port calculation take X = diag(1,0) and Y the rank-one projector onto (1,√3)/2 in each mixed doublet. The gates up to scalar are I−(1+i)X and I−(1+i)Y. In the two eigenbranches of their product with multipliers (±√7−3i)/4, let pᵢ = (1∓1/√7)/2. Multiplying gives

    Cᵢ = ⟨U_A† Y U_A X⟩ᵢ = pᵢ − 3/8 ± 3i/(8√7).

Inserting the intermediate eigenbranches at delay n yields pᵢ² + (Cᵢ−pᵢ²) exp(∓inΔ), with exp(iΔ) = (1+3i√7)/8. The symmetric branch gives zero. Taking imaginary parts gives both predictions.

## Which part of a metric response this fixes

Use the [source continuation](../../research/observer_clock/ACTION.md#1-the-coherent-action-from-the-material-service) with generators hI+2gX, hI+2gY, h = 5/108 and g = π/4. Let a,b multiply the two durations. Follow the stationary branches with **fixed weights** under this continuation. For each sweep the weighted sum of their unwrapped phase costs is

    Θ = h(a+b) + M g(a+b) − J α,
    cos α = [cos(g(a+b)) + 3 cos(g(a−b))]/4,       0 < α < π.

The second line is half the mixed-doublet trace after removing its scalar phase. This sums branch costs, as distinct from taking the phase of a mixture overlap. At a=b=1, each first derivative is h+2gp. Differentiation along (1,1) and (1,−1) gives second derivatives 32g²c/7 and −32g²c. Hence

    ∂a∂b Θ = 64g²c/7,         ∂b p_A = ∂a p_B = 32gc/7.

The last equality uses ∂a Θ = h+2g p_A by differentiating each normalized sweep eigenvector equation. It requires fresh stationary branches at each setting. A single later pulse on a fixed launch tests a separate response. With calibrated g and absolute error ε on each input frequency, errors in p,c and ∂b p_A are at most 4ε, ε and 32gε/7. At ε = .0001 the count-3 prediction and observed difference together allow .000325 error if each port also has that precision.

The Hessian difference between the two hidden launches has opposite signs along the common and opposite directions. Under any common smooth recalibration of a,b fixing the registered point, terms involving the second derivatives of the calibration cancel in this difference because the two gradients agree. The remaining congruence by the calibration Jacobian preserves both signs if invertible, and the full difference if the Jacobian is identity. An action assembled from independent functions of a and b misses the cross term in the stated coordinates. A construction using only the two undisturbed neighbouring tables as input cannot distinguish the two responses.

For the [nine resolved outcomes](area_action.md) the entropy slope on A per change of b is therefore **s ln(9/8) π/28**, or s times .0132152 nats. If this is the bulk entropy of a specified ball, the variation is admitted at fixed proper volume, and the reference for that variation saturates [stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40), the corresponding η times area slope must have the opposite value. Only a=b=1 is registered. The controlled port test checks the source coefficient there. A different coupling away from the unit gates can change the inference. Proper lapse, matched volume, the physical stress and the area premise remain open.

Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3. Replay from the repository root on the deposited chart.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.metric_response"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_metric_response"
~~~
