# One two-visit signal measures the conserved source

Observer 12 can send one colour tag to 0 after **0, 4 or 6 undisturbed visits** chosen with probabilities 16/35, 15/35 and 4/35. After two more visits the receiver's overall tag-match frequency is (5+3⟨Q⟩)/12. This holds on the whole three-colour register, including every supported variation of the [26-channel entropy experiment](../row_26/patch_charge.md).

[Calculation](prompt.py) · [Frequencies](prompt.json) · [Full operator checks](test_prompt.py) · [Timing control](patch_clock.md)

## Compare like arrivals

Use the same Level 1 follow-up on 0–16–12, visits A on 16–12 then B on 0–16, repeating. The receipt identifies the primary manifest and wiring. Each observer counts continuing records from release including waits. Draw n independently, let the path evolve undisturbed, and perform the [four-basis probe](../consensus/volume_response.md) with the sender in the next contact. At even n this is 12→0, at odd n it is 0→12. Each exchange stays in its native order.

Replace only the sender colour with a uniformly chosen one of the twelve rays X or a uniform blank. Read the opposite endpoint's match to X after exactly two visits, without a relay mark. Retain every trial. Denote the blank and tag frequencies by Bₙ,Tₙ. The calibrated contrast Cₙ = 3(Tₙ−Bₙ)/2 measures the intact pair opposite the sender. That pair was just active and its last visit preserved its own odd frequency. Thus

    Bₙ = 1/3,    Cₙ = (1+3pₙ₋₁)/8,

where pⱼ is the undisturbed odd probability before visit j, numbering from zero. At n=0 use the launch odd probability of B for p₋₁. The blank is uniform in X, so averaging the detector gives I/3. The tests independently propagate both receivers' terminal effects through the registered visits. The source inferred is that of the original input, before replacement.

## Two ways to time the probe

* **Either direction.** Draw n=0,1,2 with weights 2,3,2 over 7. The [duration identity](../consensus/duration_source.md) gives (2p₋₁+3p₀+2p₁)/7 = ⟨Q⟩. Unlike the earlier endpoint comparison, all probes take two active visits.
* **Fixed direction 12→0.** Use only even n, with weights 16,15,4 on 0,4,6. The deviation p₂ₖ₋₁−⟨Q⟩ is a sinusoid in k with cosine 1/8 per sweep. Each multiplier z obeys 4z²−z+4=0. Hence 16+15z²+4z³ = (4+z)(4z²−z+4) vanishes. Both quadratures occur even within the admitted support. A nonnegative delay draw using only 0,2,4 visits cannot cancel both, since 1,z,z² lie in one open semicircle. Six is therefore the shortest maximum delay for this fixed-direction random-start protocol.

Both give **C = (1+3⟨Q⟩)/8**. At the modular reference C = .208954. With absolute frequency error ε on each arm, the error in C is at most 3ε. Using the calibrated blank directly gives ⟨Q⟩ = 4T−5/3 with error at most 4ε.

**Control.** Colours 211 and 112 in holder order 0,16,12 both give ⟨Q⟩ = 2/7. At immediate launch their contrasts are 5/16 and 1/8. Both delay draws return 13/56 for either preparation. Randomizing the clock start, basis, replacement and terminal comparison are supplied experimental operations. The result calibrates a material signal. Inferring boundary area from its inverse still requires a [separate geometric test](../row_26/prompt_balance.md#one-held-test-with-a-ruler-or-clock).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.prompt"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_prompt"
~~~
