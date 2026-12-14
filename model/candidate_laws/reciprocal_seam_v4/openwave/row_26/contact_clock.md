# The complete joint register and a measurable phase on the same preparation

**The five observers can saturate the joint entropy bound and still distinguish an inserted phase during a wait.** Every one of 243 full records has probability 1/243 at reference. On matched copies a signed comparison by 290 changes by 1/720 when 291 applies the control. Independent uniform colours give the same 243 probabilities and zero signed response.

[Calculation](contact_clock.py) · [Frequencies](contact_clock.json) · [Preparation](contact_kernel.json) · [Native replay](test_contact_clock.py) · [Integer checks](test_contact_kernel.py) · [Contact comparison](contact_words.md) · [Receiver check](word_survey.md)

## 2a · A single stop

Use the [Level 4 release and settings](contact_words.md) with the same basis at every holder. Stop on A or B after any number of undisturbed visits. Leaders 290 and 483 read their own colours before their active contacts. Both pairs then record whether both, only the partner, or only the leader holds that leader's original colour. The waiting holder, 480 on A or 291 on B, reports its colour. Keep both initial colours, the two three-way answers and the waiting colour together. This yields 3⁵ records without assuming independent pair probabilities.

The shorter record has 108 answers. Keep the three colours and the two leader-change bits. For an answer i with k unchanged leaders there are dᵢ = 2ᵏ possible completions. At reference pᵢ* = dᵢ/243 exactly. Thus for any input with short distribution p, conditional on the setting,

    H + Z ≤ H + C = ln 243 − D_KL(p ∥ p*),      C = Σ pᵢ ln dᵢ.

H is the short entropy, Z the conditional entropy of the remaining answers. At reference both bounds against ln 243 are saturated. Averaging over the four common bases gives δH = −δC = −δZ = ln(2) δ(p₁+p₃)/4 for A, where p₁ and p₃ here denote odd rates on the two active contacts. Use links 2 and 4 for B.

## How to reproduce the reference

The supplied preparation is ρ* = (I+D/640)/243. D is a Hermitian, traceless combination of holder permutations with Gaussian integer coefficients in [the witness](contact_kernel.json), in lexicographic order of permutations of 0 through 4. In row v a permutation π selects the column with entries v at indices π(0),…,π(4). The receipt hashes this file.

To search for such a preparation, reflect the path after A and call the resulting map J. Then J² = BA. Take Hermitian real and imaginary parts of powers of J through order eleven and the identity. Require zero trace, zero adjacent pair changes and zero grouped diagonal contributions to every A record. These are linear constraints. Retain a solution with a nonzero signed wait response, clear denominators and use a small enough coefficient for strict positivity. The supplied matrix makes the following checks independent of the search.

* The maximum row sum of |Re D⁵| + |Im D⁵| is 101294348543136, below 640⁵. Hermiticity bounds every eigenvalue of D strictly between −640 and 640. Both signs give faithful preparations.
* D commutes with J, so A gives the reflected preparation and B restores it. The two leaders interchange under reflection. Every permutation commutes with a common colour rotation. Each adjacent pair has reduction I/9.
* The time effects in [the contact proof](contact_words.md) are diagonal in the chosen basis. Split a mismatch equally between its two possible reports. The grouped diagonal of D vanishes, giving uniform full records for both origins. The replay also evolves all 243 columns under the registered dynamics including electric phases. Reversing both leaders on A gives full entropy 5.49213562 instead of ln 243 ≈ 5.49306144. Changing just one pair's basis also breaks uniformity.

This is an existence test with a supplied preparation. The law has yet to select this reference as its physical vacuum.

## Varying the source and testing the clock

On separate trials 290 and 291 use the [three-visit return](../row_27/wait_loops.md). Recording 290's initial colour in that basis would destroy the launch contrast. Use independent unmarked copies for the loop and four additional repeat settings to calibrate its offset F and signed gain L. With an inserted relative phase δ during the wait, the three contrasts satisfy

    Rⱼ = F/4 + L [cos(δ+jπ/6)−1/2],      R₋−R₊ = L sin δ.

Replace a fraction t of the reference by an unlabelled uniform choice of one odd pair among all ten pairs, with independently uniform spectators. Its operator is the mean of Pᵢⱼ/81. This mixture commutes with all permutations at t = 1. At general t every adjacent odd rate is 1/3+t/15. The repeat and return comparisons give

    F = −t/30,       L = (1−7t)/360,       H′(0) = ln(2)/30.

At t = 0 the signed reading is zero on the unaltered wait and +1/720 with the +π/6 control. Replacing D by −D reverses the gain. A bound ε per hit gives at most 4ε error per signed reading. Even .0001 per hit separates the control from baseline. At t = 1/7 this comparison loses sensitivity. On unaltered trials the calibrated phase is zero modulo a turn wherever the gain is nonzero. Proper duration remains unknown.

| t | H | Z | C | Wait gain |
|---|---:|---:|---:|---:|
| 0 | 4.56886520 | .92419624 | .92419624 | 1/360 |
| 1/24 | 4.56981042 | .92321935 | .92323354 | 17/8640 |

Two [independent transmissions](word_survey.md) on this family give the opposing entropy slope −ln(2)/30. A simultaneous pair of tags is needed for the stated extension to arbitrary perturbations. [The eight local tests](contact_tensor.md) resolve motion as well.

## 2b · The geometric prediction to check

At t = 1/24 the entropy surplus is .00094522 nats. **If** these are the bulk readings of the same proper volume and the two stationarity errors total e, [the area interval theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1058-L1080) predicts η times the loss of proper area within .00094522 ± e, up to rounding. A stationary derivative by itself does not bound the finite residual e.

The [angular test](word_angles.md) uses two real rotations of a tag to predict the first variation. The [bearing test](../row_27/word_bearing.md) identifies the separate clock comparison.

The [capacity criterion](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L5106-L5142) separates the reference error, zero here, from the geometric error. For unrestricted normalized transfers at fixed mean volume the remaining requirement is that ln dᵢ − ηAᵢ equal a constant plus a multiple of Vᵢ, with the corresponding gradient test for a nonlinear reconstruction. Use independently calibrated areas and volumes on the same trials. A constant number of recorded colours does not enforce constant proper volume.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.contact_clock"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_contact_clock" "$m.test_contact_kernel"
~~~
