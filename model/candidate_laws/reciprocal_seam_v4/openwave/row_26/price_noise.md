# Can price fluctuations see a source hidden from every pair mean?

**Yes. Three simultaneous comparisons predict how often the price changes on a different instrument. A fourth preparation direction defeats that inference.** On the control, even the full distribution of each active price stays fixed. Recording the change between visits still detects it.

[Exact rates and inverse](price_noise.json) · [Calculation](price_noise.py) · [Independent replay](test_price_noise.py) · [Triple source](nested_screen.md)

## 2a · Record the simultaneous comparisons

Use [the nine holders](nested_screen.json) on Level 202, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The registration is archived. These are simulated follow-ups with supplied singlet preparations and detectors. Count each holder's continuing records including waits. Keep equal charges and the exterior fixed. Subtract the common electric contribution. One odd answer contributes π/2 radians per record in [active exchange price](action_second.md). Use odd units below.

From the supplied repeated reference ρ₀ change the preparation by Σ tₖ Yₖ/42. Here F is the five-write sweep starting with DG and

    Yₖ = (Fᵏ + F⁻ᵏ)/2 − I Re tr(Fᵏ)/42.

Allow Σ|tₖ| ≤ 1/16. Each Yₖ has norm at most two and 42ρ₀ exceeds I/6 by the [reference check](nested_screen.py). For k=1 alone allow ±1/8 since the subtracted scalar is 73/672. These preparations repeat unprobed. All 36 pair means at each stop stay fixed, checked by integer traces for k=1 through 4. Use fresh copies for each terminal stop.

After DG and GH the next three visits each have two disjoint turns. Within each pair draw one common basis uniformly among the four [three-colour settings](one_visit.md). Choose the two pairs' bases independently. Record e, the probability that **both pairs report equal names within their pair**. Include all attempts. For swaps S,T, the averaged effects for the two matches are (I+S)/4 and (I+T)/4. Their product gives e. With P=(I−S)/2 and Q=(I−T)/2, the total active price is P+Q. Fixed pair means give

    Δ Var(P+Q) = Δ⟨(P+Q)²⟩ = 2 Δ⟨PQ⟩ = 8 Δe.

This is the price variance inferred from repeated readings. The variance of the binary answers is a different quantity. For one common basis on both pairs the product formula can fail. On four identical computational names it gives 1/3 for the joint event instead of 1/4.

| Visit | Pairs | Change in e from t₁=−1/8 to +1/8 |
|---|---|---:|
| 3 | GI, BC | −139/225792 |
| 4 | CD, BF | −101/112896 |
| 5 | DE, AB | −551/451584 |

## A second instrument at a switch

On fresh trials make successive sharp odd readings for the indicated pair before and after changing the active pair. Keep the other parallel contacts out of the scored price. Their turns are disjoint from the corresponding measured pair. A pair's own turn preserves its sign. The work variable W is second minus first in this two-measurement protocol. It concerns the selected exchange contribution only. A measuring instrument can disturb later visits.

The frequency w of a unit change in either direction has effect

    P(I−Q)P + (I−P)Q(I−P) = (P−Q)² = (2I−ST−TS)/4.

This commutes with S and T. The mean W uses the second odd effect dephased by the first, (Q+SQS)/2, minus P. Its change vanishes here because SQS is another pair projector. Thus Δw is also the change in work variance. Multiply either variance change by (π/2)² for squared angular units.

| Observed switch | Δw on the same two arms |
|---|---:|
| DG → GH | −37/25088 |
| GH → GI | +449/75264 |
| BF → AB | +701/75264 |

**One terminal word verifies the switch** on any three sites of this singlet. This independent test uses an ordinary common-basis letter reading. For GH → GI at G and BF → AB at B read at the end of the sweep. No later visit after their respective internal turns touches these triples. For DG → GH read just after GH. Write E for the sum of three pair equality probabilities on the triple and T₃ for the probability all three names agree. The three symmetry sectors have weights

    p₁₀=2(E−w)/3,    p₁=1−2(E+w)/3,    p₈=4w/3.

Indeed the totally symmetric and alternating projectors sum the signed or unsigned permutations over six. The sum of swap means is 4E−3 by common colour symmetry, and the mean real three-cycle is 1−2w. The mixed sector has colour dimension eight with multiplicity two. On the symmetric sector the colour reading is uniform in ten dimensions, so T₃=3p₁₀/10. Hence w=E−5T₃. Score −2 for three equal, 1 for exactly one equal pair and 0 otherwise. This signed statistic includes all outcomes.

The [edge entropy](colour_edge.md) is p₁₀ ln 10 + p₈ ln 8. At a locally uniform triple E=1 and w=4/9. Its first variation with fixed E is (2/3) ln(64/10) times the variation of w. The full triple entropy has zero first variation there and the remaining part changes oppositely. No entropy value sets either instrument's gain.

### Two active bits suffice for the entire modular expectation

Keep both odd bits u,v from one switch. The effect of u+2v is P+Q+SQS, the sum of all three pair projectors. The first sharp comparison leaves the two parity sectors coherent internally, so the second bit already includes the missing pair. Use these [scores](price_noise.py) in nats,

    K = ln(27/10) + (ln 10)(u+2v)/3 − (2/3) ln(32/5)(u−v)²,
    Z = ln 27 − K.

In the symmetric, mixed and alternating sectors the effects of the first score have values ln(27/10), ln(27/8) and ln 27. Thus even with arbitrary coherence the means give the [reference modular expectation and colour term](nested_screen.md). K estimates logical entropy **changes to first order** at the uniform reference. Its sampled distribution is not the modular spectrum. A total variation error ε on the two-bit distribution costs at most ε ln 16 on either mean, by the score range.

One sharp pair alone cannot suffice on arbitrary triples. On 000 versus 001, testing the first two sites gives u=0 with certainty, yet 001 has a mixed component. Permute sites for the other pair. This minimum concerns the specified sharp pair instrument only. An extra colour measurement can also spoil the identity. Dephasing the shared site between visits on the normalized symmetric sum of 001,010,100 raises the second odd probability from zero to 1/3, keeping the first answer unchanged.

## Identifiability and a failure control

In the receipt let M and L be the first three columns of `joint_slopes` and `switch_slopes`. Exact elimination gives rank three for both. If only t₁,t₂,t₃ vary, use M⁻¹Δe for the dial changes and LM⁻¹Δe for the held switch predictions. Absolute errors ε per joint **difference** cost less than 662ε per dial and respectively 2.25ε, 7.25ε and 13.60ε per predicted switch difference. For per-arm errors double ε. Include independent switch errors as well.

Allow t₄ too. The recorded `blind_drive` has absolute sum 1/16. Compared with the reference, all three Δe vanish exactly. Every active price has unchanged probabilities because its support is 0,1 or 0,1,2 and its first two moments agree. Nevertheless the three changes in w are approximately +.00020062, −.00006365 and +.00012451. Errors below .00003 per arm in direct w suffice to separate even the smallest pair of settings. These are resolution requirements. No trial budget is assumed.

This supplies independent fluctuation comparisons. It leaves the identification of physical stress, common geometry, fixed proper volume, absolute rest energy and cumulative switch work open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.price_noise"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_price_noise"
~~~
