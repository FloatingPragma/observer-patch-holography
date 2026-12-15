# The end reports bound the entropy of the two central triples

**288 and 480 can read the mean of the two ordered local energies using three of their own records starting at B, four starting at A.** Changing the joint question at 291 and 481 increases this mean by .034230289 in the calibrated exchange units. An independent [price measurement](price_reference.md) predicts the same change. The entropy of the interior labels plus a positive multiple of the entropy of three end reports has a strict maximum at the reference distributions. Neither neighbouring pair rate has to be held fixed.

[Records](exterior_balance.json) · [Experiment](exterior_balance.py) · [Checks](test_exterior_balance.py) · [Interval certificate](ordered_reference.py) · [Finite inequality in Lean](ExteriorBalance.lean) · [Limit at the walls](order_limit.md)

## 2a · Keep the order the holders actually experience

Use the [six holders](six_radii.md) 288–291–290–481–483–480 numbered 0 through 5. Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Hold the exterior fixed, with one of three equal-charge colours per holder. These are calculated follow-ups with supplied preparations, instruments, timing of copies and detector settings. Count continuing records including waits from each holder's matched release. A serves 12,34 and B serves 01,23,45. The chosen stop is immediately before A or B. A B stop can be reached after one ordinary A visit from the appropriate input.

Choose one of the overlapping triples 123 and 234 uniformly. On fresh copies resolve 27 outcomes of its ordered score q at the chosen stop, keeping the triple choice. Put P=(I−Swap)/2 and T=(I+i Swap)/(1+i). For a centre with active link a and other link b,

    q = Pₐ + 2 Tₐ† P_b Tₐ = C + D,    C = sum of the three pair signs,
    D = 2i [Pₐ,P_b].

Here a sign denotes the odd projector. This is the local term in the [conserved exchange reading](pair_pressure.md), with the common electric term removed. The [order average](joint_regions.md) loses D. On the symmetric, mixed and alternating subspaces C has values 0, 3/2 and 3. D vanishes on the first and last. On the mixed subspace D²=3I/4 and the two signs have equal multiplicity. Thus the four ordered scores have multiplicities 10,8,8,1 and values 0,(3−√3)/2,(3+√3)/2,3. The script projects the lexicographic colour words onto each subspace and orthonormalizes in order. Let H be the mean entropy of these two outcome lists in nats, conditional on triple choice. Adding two region entropies as if their records were independent would double-count the overlap.

**Outside detector.** At an A stop let A occur undisturbed. At the next B, or immediately for a B stop, use the [end experiment](boundary_read.md) over B,A,B. On that first B the ends independently replace their colours by uniform tags in one shared random basis from four. They record y at that visit. Just before the final B each sends a uniform colour different from its own tag and records z after that visit. Neither end intervenes on 1 through 4. Keep every attempt.

* If either first answer matches its tag, return failure. Its probability is 8/9 on every input.
* Otherwise ask one equality question, comparing the left y and z, the two z's, or the right y and z, with probabilities 1/6, 4/6 and 1/6. Return match or mismatch. The three conditional match rates are v,u,w. Let R=(v+4u+w)/6.
* E is the entropy of the three pooled flags with probabilities (8/9,R/9,(1−R)/9). Keep the detailed histories for the calibration. Their full entropy is a different statistic.

After the first central turn, let l,c,r be the odd rates on 12,23,34. The [local mismatch calculation](boundary_read.md#1--why-this-reads-the-interior) gives l=3−8v, c=11−32u and r=3−8w. The middle comparison has one quarter of the other visibilities because **both** of its letters are transmitted with visibility 1/4. Equal response to the three terms forces weights 1:4:1 in this menu. A test of all 81 interior columns verifies linear independence and rejects uniform choice.

At B the two initial scores are c+2l and c+2r in expectation. During A both outside faces of the central pair carry zero energy current, so the [continuity equation](pair_pressure.md) preserves their sum. This gives the same prediction at either origin, on arbitrary inputs including moving ones,

    Q = mean of the two ordered scores = c+l+r = 17−48 R = 17−432 Pr(match flag).

At B a separate choice (2u+v)/3 or (2u+w)/3 reads either triple alone by the same affine conversion. At A the sum rule is sufficient. No equality of the individual scores across a visit is assumed.

## A reference that repeats with the actual visits

Take β=2 ln(2)/3 from the earlier triple comparison as a supplied scale. **This is a new preparation.** Both overlapping triples have full marginal exp(−βq)/Z at both stops, with q appropriate to the next visit. Thus per-label probabilities are proportional to exp(−β times score). Using the earlier symmetric preparation instead misses the split of the mixed sector. No external kick restores the new reference between visits.

The [construction](ordered_reference.md) uses five modes of the registered two-visit exchange and one uniform input. All six weights are positive. The experiment checks every matrix element of both triples through the next visit. The common mean is Q₀=.575506383 and R₀=.342176950. In the control with no exchange the next pair means still agree but the ordered score misses by .301303. [One visit at the wall](order_limit.md) prevents extending the same calibration to every triple.

## A finite entropy identity

Let Δ denote a change from these reference lists. For each triple take the relative entropy of the observed 27 probabilities with respect to its reference and average the two results to get Dᵢ. Let Dₑ be the relative entropy of the three flags with respect to their reference. With natural logs define the fixed detector coefficient

    K = 432 β / ln[(1−R₀)/R₀] = 305.42220514.

Expanding the logarithms of the reference weights on the two lists gives

    ΔH = β ΔQ − Dᵢ,       ΔE = −(β/K) ΔQ − Dₑ,
    ΔH + K ΔE = −Dᵢ − K Dₑ ≤ 0.

The first identity uses the two Gibbs lists. The second uses the unchanged failure probability and the end measurement of Q. [Lean](ExteriorBalance.lean) checks the log expansion, positivity with zero frequencies allowed, and the implication given the two log scores. One may apply the divergence lemma to each interior list separately, or use the 27-label pooled list and subtract the entropy gain of pooling. Equality requires both interior lists and the flags to equal their respective references. Different preparations can give those same lists. Along any two-sided differentiable family through this reference the derivative of H+K E vanishes. A finite entropy gain forces E down by at least the gain divided by K. This improves on the [endpoint-only inequality](rim_information.md), which holds a nearest-neighbour sum fixed, using a different instrument and preparation.

## Shared signals and controls

Use the [two pointer operations](../row_19/shared_pointer.md) on 291 and 481, pooling all outcomes. The moving controls use a single changed colour at 291 or 481 in equal amplitude with relative phase ±i. The three-colour control writes 1231 on 1234. Values below use fresh matched copies at B. The two signs of motion exchange their means at A. Both pointer rows agree across origins for these pooled quantities.

| Input | Q | R | ΔH | ΔE | −ΔH−K ΔE |
|---|---:|---:|---:|---:|---:|
| Reference | .575506 | .342177 | 0 | 0 | 0 |
| Sum | .825416 | .336970 | .070289 | −.00038482 | .047243 |
| Difference | .859646 | .336257 | .069476 | −.00043857 | .064474 |
| Motion + | 1 | .333333 | −2.183651 | −.00066164 | 2.385729 |
| Motion − | .5 | .343750 | −2.183651 | .00011363 | 2.148946 |
| Three colours | 1.5 | .322917 | −1.875399 | −.00149116 | 2.330832 |

Changing sum to difference changes the **unconditional** match flag by −.0000792368. Absolute error below .000039 per flag probability preserves the sign. At the reference the corresponding difference between the two entropy slopes, varying the probability of each intervention from zero, is β times .034230289, or .01581775 nats. The two finite entropy gains above occur away from the reference and have the reverse ordering. The independent [work check](price_reference.md) resolves the same mean change and a pressure change at 290 for the A input. The B pressure comparison needs an outer triple. Dephasing the shared pointer removes the contrast. For the two finite entropy tests, errors of 10⁻⁶ per interior and exterior outcome suffice at fixed reference calibration. All pointer and reference label probabilities exceed .001, so each entropy term has derivative magnitude below 7. Using this bound also on the three flag probabilities gives a combined error below .014 on a difference including both endpoints. This is a precision requirement on calculated probabilities.

## Two separate predictions from one change of question

Keep the end comparisons separate. Before B use R₁=(v+2u)/3 for 123 and R₂=(w+2u)/3 for 234. At an A input let d be the initial difference of odd rates on 12 and 34. Pulling the two B scores through A gives

    Q₁ᴬ = 17−48 R₂ + d,     Q₂ᴬ = 17−48 R₁ − d.

For the three pointer settings including the untouched reference, d vanishes. Both pairs initially have the same rotation-invariant marginal. Discarding either pointer answer dephases a single site in each pair, taking both odd rates from p to (1+p)/4. Thus the detectors simply exchange sides at A. For general inputs [measure the extra term](individual_ends.md). The [active link prices](price_profile.md) offer an independent test of each score.

At **either** origin changing sum to difference raises Q₁ from .825416018 to .893876596 and leaves Q₂ at .825416018. In fact all the second triple's probabilities agree because site 1 is discarded there. The first triple's unconditional match flag falls by .000158474 and the second's is unchanged. The separate flags use the same K and satisfy the finite identity above with one triple at a time on this family. The [test](test_exterior_balance.py) verifies both identities and checks that the individual predictions survive the change of origin.

A useful small variation is the difference of the two intervention slopes at the untouched reference. On the finite colour algebra take the reference plus t times the difference of the two normalized preparations (difference minus sum). Both signs are allowed mathematically for |t| ≤ 1/30000. The reference has a uniform weight above .034 on 729 words and the perturbing operator has norm at most one. A physical use of this variation needs admissible preparations on the same apparatus. The two one-sided mixture experiments already give its linear response by subtraction.

There is also a finite preparation of the two signs if extra controls are available. Put N=729. For t positive replace weight Nt of the uniform component by weight t of the difference arm and weight (N−1)t of the complement of the sum arm. For each known pure component of the latter arm, choose uniformly among an orthonormal completion excluding that vector. The complement averages to (I−ρ_sum)/(N−1). The pooled pointer can be sampled as a mixture of three phase powers, so this only requires preparing known alternatives. The net change is exactly t(ρ_difference−ρ_sum). For negative t exchange arms and use |t|. At 1/30000 the required uniform weight .0243 is available. This construction assumes the additional preparation menu. It proves no fixed proper volume. The two pooled match rates at opposite endpoints differ by only 5.28×10⁻⁹, so measuring the unmixed arms and using linearity is much less demanding.

The full-rank triple reference has −log ρ₀=βq+log Z. Differentiating −Tr ρ log ρ at unit trace therefore gives β Tr(q δρ), exactly the derivative of the entropy of its measured labels even for coherent perturbations. This equality is first order. The two finite entropies can differ. In nats per unit t the resulting slopes of the first and second triples are **+.0316355 and zero**. This is a spatially resolved prediction for the record entropies. It is still conditional which physical regions, if any, they represent.

## 2b · Which part of the gravity proof is still missing?

The result connects an exterior measurement to a source in the actual order of visits. K converts between **two record entropies**. It is detector-dependent. Replacing half the successful comparison bits by a blank of match rate 1/3 changes K to about 592.97 without changing any interior measurement. The same physical geometry would have to account for both calibrated experiments. It would be circular to define its area by forcing this balance.

For a [physical stationarity test](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1026-L1041), identify each region independently and compare its boundary at fixed proper volume. For the variation above, if the two triples describe the required regions and their interior entropy is the physical one, stationarity predicts **η δA₁ = −.0316355 and η δA₂ = 0** in the same units. Measure both with the geometry calibration held fixed. Averaging can conceal opposite errors. Independently test the small-ball material relation δH = 2π(4πℓ⁴/15) δTᵤᵤ with its stated errors in natural units. An exchange score in odd-gap units and a signed derivative of the action do not supply this physical stress by themselves. The [five contact angles](contact_angles.md) test the dynamics while leaving a local clock ambiguity. The [signed port ruler](triangle_area.md) gives the two central triangles equal area under any shared reciprocal calibration. A [separate Level 2 test](five_reference.md) realizes the same central marginal with three response directions. The [current guide survey](../row_27/survey_access.md) lacks transverse distances. Enough directions, shrinking regions and a universal stress and coupling are still needed. The [47 prepared Level 202 groups](../row_28/colour_records.md) admit the same colour operators and end protocol, with the stated fixed exteriors. This transfers the calculated comparison, without establishing a cosmic horizon or an archived gravitational signal.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.exterior_balance"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_exterior_balance" "$p.test_contact_angles" "$p.test_individual_ends" "$p.test_price_reference" "$p.test_order_limit"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ExteriorBalance.lean)
~~~
