# First replies predict the fifth local record

**Observers 481 and 480 can tell two preparations apart by count two.** Using six first-arrival settings through count four, the five stations can predict which repeat rate 291 will see on the fifth visit. A measurement of the conserved exchange response now has two independent implementations. [Local and direct controls](reply_gains.md) calibrate the first replies with unknown station gains. The same calibration as on three holders gives an entropy balance. Interpreting the signals as measurements of geometric area requires another test.

[Experiment](first_replies.py) · [Probabilities](first_replies.json) · [Tests](test_first_replies.py) · [Local conservation](source_transport.md) · [Nested entropy and area test](regional.md) · [Calibration on three holders](prompt_balance.md) · [Lean implications](ReplyBalance.lean)

## 2a · Three paths and two kinds of trial

Use the four registered bridges on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The archived [wiring and exterior](shared_relays.md) give 291–290–481–483–480 with priorities 21,24,1,2. These are simulated follow-ups in the equal-charge colour sector. Count continuing records, including waits, from the agreed release, with no conversion to proper time.

At age n on a fresh copy, choose three consecutive stations. Name their paths L, M, R in order from 291. Send across both contacts starting on the one that goes next. At even ages the paths run 291→481, 483→290 and 481→480. At odd ages reverse all three. The sender replaces its stock by a ray chosen uniformly from the [twelve settings](../consensus/volume_response.md#compare-the-two-ends), or by an independent uniform blank. The receiver checks for the chosen ray. Keep all attempts and leave simultaneous contacts live. Write T, B for the two match probabilities.

    C = (3/2)(T − B),     r = (8C − 1)/3.

Before two more records the contrast is zero. At first arrival B = 1/3. Write pᵢ for the odd projector on link i and Tᵢ = I−(1+i)pᵢ for its turn after removing the common electric phase. For a path using a then b, r is the mean of T_c† p_b T_c just before launch with c = 2b−a and a missing turn interpreted as identity. The receiver can be busy with c while the sender makes first contact. Ignoring that turn changes the prediction.

Trace out the replaced stock. For the remaining pair average the two-turn hit effect against the chosen input. The twelve rank-one inputs X have mean I/3 and mean X⊗X = (I+swap)/12. Applying these to the blank and difference terms gives I/3 and (I+3p_b)/12 respectively before pulling back through c. The tests compare the entire pair effect including off-diagonal terms, then check both reconstructions below as matrix identities on all 243 colour words using exactly representable dyadic entries.

## Which future result can they predict?

On different copies measure the undisturbed outer and inner active odd rates at each visit, or use [one local colour repeat](live_source.md) to infer each rate as 3−4 Pr(repeat). With weights by visit (2,0), (2,1), (1,2), (2,1), (2,0) the sum is the [conserved score Q](source_transport.md). The same Q follows from just six two-contact settings, where Lₙ etc. denote r at launch age n.

    3Q = 8 L₀ + 6 (L₁ + M₁ + R₁) + 4 M₂ + 9 R₂.

The weights on the right sum to 39. Averaging **contrasts** with these positive weights gives C̄ = (1+3p)/8 where p = Q/13. [The setting test](reply_design.md) proves minimality among the nine available settings and identifies the cost of forgetting the path.

On the two [coherent launches and the marked control](source_transport.md#2a--a-terminal-comparison) the first four active sign histograms agree. Subtract their weighted sum from Q and divide by two to predict the fifth outer odd probability. Compare the predicted repeat to a separate fifth-visit computation. These are exact model probabilities from different instruments in the same simulation.

| Launch | First contrast 481→480 | Pooled C̄ | Q | Repeat at 291, predicted | Direct |
|---|---:|---:|---:|---:|---:|
| Minus | .3125 | .223077 | 3.4 | .5921875 | .5921875 |
| Plus | .1625 | .200000 | 2.6 | .6921875 | .6921875 |
| Marked | .2375 | .211538 | 3 | .6421875 | .6421875 |

If each input hit or repeat is accurate to ε, Q costs at most 104ε, the first four terms 44ε and the difference of predicted repeats 37ε. At ε = 10⁻⁵ that last uncertainty is .00037. This is a required precision, with no finite-sample assumption.

## Where is the difference?

A different six settings give all five local scores through count four.

    q₀ = 2 L₁
    q₁ = 2 M₀ + L₁
    q₂ = 2 L₀ − 2 R₀ + 2 M₁ + R₂
    q₃ = −2 R₀ + 2 M₁ + 3 R₂
    q₄ = 2 R₀.

The [one-marker proof](test_reply_design.py) gives only one linear dependence Z among the nine effects. Any changed solution adds Z times one row. It activates R₁ and M₂ and can eliminate at most one of the current six rows because their ratios to the corresponding entries of Z are distinct. The same trace-preserving perturbation argument as for the total gives uniqueness of this six-setting subset even for nonlinear recovery on all mixtures.

Alternatively use only L and R, so the three stations 291, 481 and 480 handle all sends and detections. The `decoder` in the receipt multiplies the ten r readings ordered L₀, R₀, …, L₄, R₄. The ten effects have rank ten already on the one-marker subspace and annihilate the symmetric ray. The coefficient of R₄ for Q is −2, so this instrument needs that last launch to work on every input.

Repeat from successive origins, reflecting the paths and output order for odd origins. Subtract each prefix sum at the next stop from the current one to get the signed outward flux across that cut. The receipt gives the raw trials through launch age eight for the overlapping checks. The difference of .8 between minus and plus moves from 480 toward 291 one place per visit. The four flux differences are −.8 in turn on links 4,3,2,1. This matches the local branch comparison with no intermediate measurements on any one copy.

## One stationary information balance

Draw one of the eight nonzero active sign settings above with its weight divided by 13. On an undisturbed copy refine that sign into six symmetric or three antisymmetric outcomes in the supplied basis. Record every outcome. H is their Shannon entropy in nats conditional on the chosen setting. At the [common reference](overlap_reference.md) every pair is uniform within each sign with odd probability p₀ = .2238760453. The histogram and first-reply trials are separate.

At given mean p, the maximum entropy is h(p) + (1−p) ln 6 + p ln 3, with h binary entropy. Uniformity within signs and equal p across settings attain it. Its slope at p₀ is s = ln[(1−p₀)/(2p₀)] ≈ .5500725326 and the second derivative is at most −4. Therefore

    δH = s δQ/13,     ΔH ≤ s Δp − 2 (Δp)².

Keep K = s(1+3p₀)²/24 ≈ .06404542 from the three-holder calibration. Define the detector reading P = K/C̄. The [scalar proof](ReplyBalance.lean) then gives

    δ(H+P) = 0,      Δ(H+P) ≤ −(2−3s) (Δp)².

The derivative follows by differentiating at the interior reference probabilities. Lean proves the finite inequality given the entropy bound and detector calibration. The one-percent, uniform and second-harmonic trials give changes of −.00000133, −.01270202 and −.00369653 nats. The `same_triples` control has unchanged Q and C̄ but loses .00003758 nats. Thus the source predicts the derivative, leaving genuinely independent information in the finite entropy change. On the common plane the derivative of the [triple and overlap combination](source_transport.md#which-entropy-has-this-source) is 26/7 times this derivative of H. Neither choice gives the entropy of the entire five-holder record by assumption.

## 2b · Could these tags define the shared area?

For direct neighbours both ways C = 1/2. Take the long leg from either end to 481 and the two direct legs back. Divide the product of the contrasts by the reversed product. Compare the same loop in two preparations. If each contrast factors into a fixed directed efficiency, preparation-dependent send and receive gains at the two stations, and a reciprocal kernel, the loop ratio must be unchanged. [Lean](ReplyBalance.lean) checks the cross multiplication. Station gains must be common across the appointments within one trial.

Both loops give 1 on the reference and 1.0576307364 on the stationary second harmonic. Even with absolute error 10⁻⁵ per raw rate the cross-trial ratio exceeds 1.0555. Thus this shared transmission model fails. Material propagation or settings with varying gains need separate treatment. The [four-station optical test](../row_27/beam_chain.md) also tests preparations where both directions agree.

**What reaches the Einstein argument?** For [G2–G4](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293), the modular response of this particular register equals a conserved, measured variation of the weighted exchange action up to a known factor. The weights refer to the instrument. Independent identification of the metric variation, material stress and proper region is still needed. P is calibrated in nats. Whether a fixed-proper-volume survey yields η δA = δP is open. A measurement of the material by the boundary signal alone cannot supply both sides. No force, lensing, gravitational mass or change of law follows from these tests.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.first_replies"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_first_replies" "$p.test_reply_design"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ReplyBalance.lean)
~~~
