# Can one observer read a conserved response of the contact action?

**Holder 16 can recover it from three colour-repeat rates.** Holders 0 and 12 can check it using the [two endpoint pulses](volume_response.md). For any release in this comparison, the result is the conserved part of the action's sensitivity to a common change of contact duration. It agrees with the instantaneous material response on stationary preparations. Two independent phase readings exclude treating the sweep phase itself as this response with one scale and offset.

The distinction matters for the [Einstein premises G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253). A conserved sweep observable misses an entire measurable entropy variation. A proper stress could include local transport or switching work. This experiment counts three visits on two links. It has no survey of a physical ball.

[Calculation](duration_source.py) · [Readings](duration_source.json) · [Checks](test_duration_source.py) · [Regional comparison](area_action.md)

## Two ways to weigh the same release

Use the same simulated Level 1 preparation on 0–16–12, with a lower held at 3 and three colours on the path. Each observer counts continuing records from release including waits. The first visit is A on 16–12, then B on 0–16, alternating. On separate copies let pₙ be the odd probability of the next active pair after n counts undisturbed. At 16 measure colour immediately before and after that visit in the same basis and count every trial. Average uniformly over the [four bases](volume_response.md) to get the repeat rate rₙ.

    pₙ = 3 − 4 rₙ
    q = (2 pₙ + 3 pₙ₊₁ + 2 pₙ₊₂) / 7

After the first colour measurement the repeat probability is one half plus half the chance that the other colour matches. Averaging the same-colour projector over those bases gives (I + swap)/4, so the formula holds even for asymmetric inputs. Early measurements change the flight. Use each copy for only one before-and-after comparison.

Independently apply the terminal endpoint pulse to fresh copies after zero and two counts. For each pair the tag-minus-control match difference Δ gives p = 4Δ − 1/3. In order B,A at each stop these read p₋₁,p₀,p₁,p₂. Here p₋₁ denotes B at launch. A visit to B preserves its own sign. Both sliding triples return the same q as holder 16. The receipt compares six local visits and the two endpoint stops. Errors at most ε in each raw probability give errors at most 4ε locally and 8ε remotely, including the controls and supplied settings.

## Why three readings suffice

Write A and B also for the full swaps, C = ABA for the end swap, X = (I−A)/2, Y = (I−B)/2. Each registered gate Uⱼ up to a scalar is (I+i j)/√2. Let F be the sweep U_B U_A relative to 111. At launch the weighted comparison on p₋₁,p₀,p₁ has operator

    Q = (2Y + 3X + 2 U_A† Y U_A)/7
      = [7I − 2N − (A+B+C)]/14,
    N = A+B + i(BA−AB)/2.

The [switch calculation](../../SPEC.md#the-local-comparison) gives the conserved N. The sum of the three swaps commutes with both gates. The additional term distinguishes how the three colours transform under permutations. Conjugating the formula with A,B interchanged by U_A returns Q at launch, so advancing by **one visit** leaves the mean unchanged with the active link exchanged. The tests also check the recurrence on all 27 inputs as a matrix identity using Gaussian integers.

Subtracting consecutive weighted sums shows that pₙ−q is a sinusoid with cosine −3/4 per count, since 2z²+3z+2 = 0 for its two multipliers. Three equal consecutive p's therefore imply pₙ = q at every stop. No pair of distinct integer delays can replace the three in a fixed linear average valid for every input. Both sine and cosine occur by shifting any nonconstant trial one visit and reflecting the ends. Two terms could cancel their phases only for a root of unity, which would make z+1/z = −3/2 an algebraic integer. This minimum concerns averages of the active sign alone.

## What the action predicts independently of entropy

On the chosen support the electric price is h = 5/108 on every word. Set g = π/4 from the [independent contact calibration](../local_energy/BRANCH.md). Use the source [interpolation](../../research/observer_clock/ACTION.md#1-the-coherent-action-from-the-material-service) with H_A = hI + 2gX and H_B = hI + 2gY. For comparison consider a dimensionless common duration d multiplying each generator and hold the order fixed. Only d = 1 is registered. For U(d) = exp(−idH_B) exp(−idH_A),

    i U(1)† U′(1) / 2 = hI + g(X + U_A† Y U_A).

On any preparation stationary under a whole sweep the active means are two-periodic. The recurrence forces both to equal q. Thus projecting the right side onto its blocks of equal sweep phase gives exactly **hI + 2gQ**. Equivalently, within each branch this is the derivative of the unwrapped phase cost per count. It is also the long-run mean of the instantaneous prices for any release, recovered without waiting for that limit. Three local repeat rates determine this mean up to the common scalar using no entropy data. On a stationary variation about the [reference](area_action.md), either full nine-outcome entropy has slope ln(9/8) δq.

**Independent phase control.** Use symmetric and mixed branches within the admitted 26 directions, supplying the uniform mixture on each selected branch. Compare one sweep coherently with a matched hold calibrated on 111, using the [two quadratures](area_action.md) on new copies. The relative gate is I−(1+i)X on A and similarly on B. On the symmetric subspace F = I. On each two-dimensional permutation representation, A and B are reflections with tr(BA) = −1, so tr F = −3i/2 and det F = −1. Hence the two mixed multipliers are (±√7−3i)/4. The three projectors have ranks 10,8,8. The excluded alternating ray has multiplier −1. On the mixed space A+B+C = 0 and N = F + F†. These facts give the following predictions.

| Preparation | q from repeats | Relative duration response 2gq | Relative sweep phase cost per count |
|---|---:|---:|---:|
| Symmetric | 0 | 0 | 0 |
| Low | (1−1/√7)/2 | .488546 | .424031 |
| High | (1+1/√7)/2 | 1.082251 | 1.146765 |

Use phase costs −arg F divided by two on the displayed branch. After subtracting the symmetric reference, q_low E_high − q_high E_low = .0645145 for the two phase costs E. A common affine conversion would give zero. For .001 error on every repeat or plus frequency, including preparation and reference, differences have errors at most .008 in q and asin(.002√2) in E. Using the column sums 1 and π/2 and including both cross errors gives determinant error below .01545. No conclusion about arbitrary choices of phase winding follows. An actual duration scan would require a protocol for changing the gate time. The derivative uses the specified generator continuation.

## What every conserved sweep reading misses

Let P remove the alternating ray, R = P/26 and M = (2I−AB−BA)/3 project onto the two mixed branches. Set c = √(3/14). Direct multiplication gives (X−Q)² = c² M. The two mixed eigenvalues of Q sum to one and (X−Q) anticommutes with Q−I/2. Thus Z = (X−Q)/c connects only the two different sweep phases. **Every effect commuting with the sweep gives identical frequencies** on R + tZ and R − tZ. This includes the entire phase distribution. Also any conserved Hermitian estimate of X on P has operator-norm error at least c, because its off-diagonal block between these branches vanishes while that of X has norm c. Q attains the bound.

For |t| < 1/26 these are two-sided allowed preparations. Common colour rotations commute with them and the gates, so all single-holder probabilities stay uniform in every basis on undisturbed copies. At launch on R + tZ,

    p_A = 4/13 + 16 c t,       p_B = 4/13 − 12 c t,       q = 4/13.

At t = ±1/52 the first repeat rates at 16 are .637468 and .708685. The pulse at 12 gives tag rates .529198 and .457981 with both controls 1/3. Each observer can resolve the difference at .001 precision. The [shared scalar volume test](volume_response.md) would keep any volume independently available from either pair fixed. This need not hold for distinct regional volumes or a reader using histories.

On this direction the instantaneous A entropy derivative at R is 16 c ln(9/8) = .872367 nats per unit t. If the direction is admitted at fixed proper volume and the specified register is the bulk entropy, assigning its entire stress change to any conserved sweep reading would leave at least this much residual in the first [regional estimate](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159). A locally conserved tensor can have time-dependent density and flux. Averaging the entropy derivative over the three delays instead changes the regional comparison.

## A calibration that could fail even on stationary variations

Suppose a contact count has proper duration τ and a uniform lapse change at fixed spatial geometry multiplies exactly this material action's Hamiltonian term by d, without another source varying. In natural units the lapse derivative of the material action is minus the integrated rest-frame energy density times τ per count. This follows from the Hilbert variation with inverse temporal metric −1/d² in proper-time coordinates at zero shift. If the same ball of volume V contains the whole response, uniform throughout, its vacuum-subtracted stationary change would therefore give δT = 2g δq/(τ V). This is an extra physical identification.

For the [small-ball coefficient](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1101) C = Vℓ/5, an independently measured ℓ/τ must then satisfy, for exact first-order matching on a nonzero stationary variation,

    ℓ/τ = 5 ln(9/8)/(4πg) = .05966958.

Such variations exist as register changes, for example transferring a small probability between the symmetric and low preparations at R. At other surveyed ratios the magnitude of the bulk residual is |ln(9/8) − 4πgℓ/(5τ)| |δq|, before any stress errors. This supplies a target for [clock_bulk](Balance.lean). The result cannot calibrate the radius by imposing the desired equality. Proper regions, lapse action, stress transport, area and its independent normalization, and coverage of the geometric directions remain open. No spacetime action or Newton coupling follows yet.

## Replay

Release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt checks the preceding release and pulse calculation. Add `--mounted` to the first command for the mounted release.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.duration_source"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_duration_source" "$p.test_volume_response" "$p.test_area_action"
~~~
