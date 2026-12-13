# Can an empty neighbourhood supply a new charge comparison?

**It can in a four-holder calculation, but a one-count activation fails the range test.** The same rule also converts almost every vacant preparation on the second activation. This is a rejected shortcut. It changes the allowed operations and is excluded from the v4 scorecard.

[Reaction](study.py) · [Reports](readings.json) · [All 25 terms](test_star.py) · [What its price can fix](../price/README.md) · [Level 1 source](../../SPEC.md#which-clock-and-which-order)

## Smallest inventory change on the existing alphabet

Preserve total electric charge Q and the central generator Y in the [price comparison](../price/README.md). The primitive change in colour, upper and lower counts is (3,1,1). A determinant double accommodates both weak counts. Each colour needs its own holder. Thus any change of these counts uses at least four holders and changes ordinary load by a multiple of five. At width four the low side must be four vacancies and the high side three colours and a double, up to placement. This lower bound assumes no external stock or charge reservoir.

A common port turn with colour and weak blocks C and D multiplies the alternating colour triple by det C and the double by det D. Their product is one. A fixed phase on the double instead leaves a nontrivial colour phase. Maintaining the booked gauge action is possible here. It does not force a transition rate. Closed comparisons with auxiliaries returned independently of a single input still preserve its central generator. Indeed any constant shift of the five-level generator under unitary conjugation vanishes by trace. This retains the 3+2 bound on that code, with no claim for independent turns on four holders.

## Calculation

Use observer 0 with enrolled peers 16,3,4 at local ports 3,1,10. Choose the cyclic order with negative determinant of the oriented three-dimensional port frame. Each position j of the double, centre first, has six signed colour arrangements in the other slots with amplitudes sgn(permutation) (−1)ʲ/√6. They are invariant under cyclic leaf relabelling. Reversing orientation reverses the sign. Retain the same orientation between visits.

Write X for the involution exchanging empty with either the central-double arm or the normalized sum of all four arms. Leave the orthogonal complement fixed. Each term writes minus the leaf's charge on the corresponding outward central link, with the opposite reading at the leaf. The central write is (−1,−1,−1). Moving the double to leaf j changes entry j to 3. Give an isolated activation the v4 generator with X replacing the exchange. The interaction is new. The 25 reports reduce to five because the electric price is constant over colour permutations. The control computes the full 25-dimensional evolution. A complete activation is a supplied multi-contact comparison with no calibrated duration on the parent clock.

| Start with four vacancies | Occupied after one activation | After two | Residual occupation after full X, one field count, full X |
| --- | ---: | ---: | ---: |
| Central double only, zero field | .499966 | .999687 | 0 |
| All placements, zero field | .499663 | .997178 | .001028 |
| All placements, initial (0,1,−1) | See [records](readings.json) | .997153 | .003767 |

The empty input carries mean interaction work 6g on activation. The balance check prices the isolated contact, leaving the cost of turning it on undecided. An ordinary untouched vacuum is therefore a poor source for this comparison. An upper at one leaf in place of a vacancy has the same electric charge and lies outside both arms. It switches off all activity on the other leaves. A distant leaf changes its detector statistics at distance two. Any interpretation as one ordinary nearest-neighbour count would violate the [range test](../../SPEC.md#three-terminal-comparisons). A local implementation would need multiple contacts and an account of the intervening records. It would also have to specify how released doubles meet the original repair.

## Why some comparisons miss the effect

For a balanced incoming central field b the change in the sum of squares for the centre arm is 3−2Σb = 3. It is blind to the background. A leaf arm instead gives 11+8bⱼ. At (0,1,−1) the two corresponding mean writes after two activations differ by .181201. Reversing the field reverses that contrast. The readings use fixed exterior compensation for each preparation. They measure sensitivity to the local field.

A stronger restriction applies to a proposed exact return. Allow any **finite** coherent list of integer link translations and ordinary electric phase counts, with amplitudes independent of b. Require all histories to have the same duration and return every auxiliary to its original value. Compare against idle over that duration. Each history contributes a constant times exp(−i m·b/54) for integer m, by expanding each squared field and cancelling the common b² term. On b = (u,v,−u−v), combine coincident frequencies. Exact reset for **every** integer u,v requires the resulting finite sum to have modulus one.

Distinct integer frequencies on these two coordinates are independent on the integer grid. In one coordinate the phase bases are distinct since 2π is irrational, so consecutive samples give an invertible Vandermonde matrix. Apply this argument in each coordinate. If two or more coefficients survived, choose a direction with unique greatest and least frequency projections. The corresponding extreme difference in the squared modulus has exactly one nonzero coefficient, contradicting constancy. Only one frequency can survive. The return phase is affine modulo a full turn and has zero mixed second difference. Such an exact reset adds no curvature to the electric price on this detector.

This argument excludes neither approximate reset nor a joint exponential acting during a change of flux. A residual excitation, a variable wait or a responsive apparatus changes the hypotheses. In particular it gives no general exclusion of scale dependence. [Two independent charged probes](../scale/README.md)

From the research root run `python -B -m model.candidate_laws.reciprocal_seam_v4.research.star.study`.
