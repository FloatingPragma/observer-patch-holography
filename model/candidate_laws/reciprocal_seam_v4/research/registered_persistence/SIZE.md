# How far apart can the four reports get?

**Registered v4 gives a finite window on every allowed tree.** Start the three colours in the alternating combination and one lower within diameter three. Leave every other holder vacant. At any separately chosen stop through count 37 the probability of the same sign and diameter at most 63 is at least **.999467515**. This is a speed bound. No fitted packet or small box is needed. The estimate grows with the waiting count.

A [different bound](#when-the-same-interaction-stays-active) holds at all times if the free generator stays fixed. The registered schedule changes that generator. Neither proof identifies a physical electron.

[Trial plan](PLAN.md) · [Source](quartet.py) · [Terminal reports](quartet.json) · [Bounds](bounds.py) · [Margins](bounds.json) · [Independent checks](test_persistence.py) · [Lean](Persistence.lean)

## What the small detector sees

Use all seven enrolled contacts of the first two shells around observer 0, with both ends agreeing on each priority. The [Level 1 source](../../SPEC.md#which-clock-and-which-order) supplies the wiring. Use the [earlier central preparation](../price/STAR.md#a-missing-weak-index-is-a-physical-four-stock-comparison) with zero exterior. The lower is at 0 and the colours at 16, 3 and 4. The other four owners 12, 1, 7 and 8 start empty. The [receipt](quartet.json) gives the seven initial electric readings and five layers per sweep. The eight holders form an enrolled tree. The 80-holder graph with cycles is outside this registered calculation.

At a matched count the holders report occupancy and charge. For the four occupied holders take the maximum of the six pair distances in enrolled links. Test the three colours jointly for the alternating sign using the [same permutation comparison](../continuous_repair/QUARTET.md#the-observer-test). Keep all locations. The sign projector is the signed sum of the six permutation operations divided by six. A separate copy may test a return to the original four addresses. No lower location or individual colour is selected after release.

| Count | Original set | Diameter 2 | Diameter 3 | Diameter 4 |
|---|---:|---:|---:|---:|
| 0 | 1 | 1 | 0 | 0 |
| 1 | .25000 | .25000 | .50000 | .25000 |
| 6 | .00705 | .00705 | .15755 | .83540 |
| 37 | .01256 | .02128 | .36957 | .60914 |
| 1,024 | .03528 | .06036 | .34149 | .59815 |

Every released comparison keeps the sign. Simultaneously renaming any two colours commutes with the swaps and all link prices. The alternating subspace is therefore invariant, including when two occupied neighbours exchange. An equal mixture of the six orders instead gives sign probability 1/6. An unsigned symmetric launch gives zero. On the same eight holders whole transfers followed or preceded by diagonal prices also keep the sign. At count six their diameter is below four with certainty. The eight-holder detector saturates at four. A large fraction of arrivals reach its boundary, so it cannot decide the larger-scale size.

The calculation evolves all 1,680 words with their unique links. A second implementation exponentiates each full sparse layer through count six. At the first count two disjoint moves each have detuning 1/216 from a new unit of electric square. This gives probability .249996272 of diameter four. Replacing either arm by an exact 50–50 splitter would lose this check.

## A bound independent of the walls

Use [registered contacts](../../SPEC.md#the-local-comparison) on an arbitrary finite tree. Keep the same four labels and all other holders vacant. Allow any coherent shape with diameter at most d₀, any lower position, any fixed exterior and any priority. Assume the initial alternating sign. To count a failure at aperture R, ask whether **any** of the six label pairs end at distance at least R. This event ignores the colour names and commutes with the sign test. It needs no individual label reading in flight.

Fix one pair. Weight each amplitude by 2ᵈ for its current pair distance d. The squared norm is the mean of 4ᵈ. A layer factors into disjoint contacts and idle electric phases. A contact involving neither label leaves the weight unchanged. If it involves both, their distance stays one. A contact moving just one changes distance by one on a tree. In a two-word block the diagonal scaling therefore multiplies one transfer amplitude by two and divides the other by two. For a fixed word there is no amplification.

Write p for the ordinary transfer probability. The squared singular values of the weighted block have product one and sum 2 + 9p/4 by inspection of its four entries. With g = π/4 and w² = g² + detuning²,

    p = (g sin(w)/w)² ≤ 1/2.

On [g,π] this follows from decreasing sin(w)/w. For w ≥ π use g/w ≤ 1/4. Thus the larger squared singular value is at most (25+√369)/16 < L = 691/250. Each layer acts on at most two contacts involving the pair. More precisely, the unordered pair of endpoints or idle singletons containing the labels is fixed throughout that layer. In each such block only those contacts contribute a factor. The other operations preserve the weighted norm. Its square grows by at most L² per count.

Sum over the six pairs and apply the elementary bound 4ᵈ ≥ 4ᴿ on a miss. The result, capped at one, is

    Pr(diameter ≥ R at count n) ≤ 6 L^(2n) / 4^(R−d₀).

[Lean](Persistence.lean) checks the transfer inequality and induction. [Rational arithmetic](bounds.py) checks the margins. The bound holds separately for every n and for mixtures of the stated inputs. It makes no claim about a trajectory measured at every count. For a measured initial tail η outside this launch subspace, the triangle inequality gives a conservative failure bound (√bound + √η)², capped at one. Use the joint size and sign projector to define the launch subspace.

| Count | Aperture R | Upper bound on failure for d₀ = 3 | Whole-transfer diameter on the alternating path |
|---|---:|---:|---:|
| 37 | 64 | .000532485 | 75 |
| 38 | 64 | .004068017 | 77 |
| 64 | 96 | 1 | 129 |
| 64 | 104 | .000306875 | 129 |

Use the [456-seat path](../tie_code/PATH.md), starting on indices 216 to 219 in any lower order. For the control, supply alternating even and odd bonds, beginning even. This is a fresh priority for the stress test, independent of the archived path priorities. The registered inequality covers this very order too. Change only the contact to a whole exchange with the electric phase. The even addresses move right and odd ones move left at every count until a wall. Neither end matters through count 64. [Both the direct trajectory and full permutation](test_persistence.py) give the tabulated diameters. This isolates the dependence on transfer strength. Dropping the electric term still satisfies the registered inequality. A freely dispersing signal can pass it.

## When the same interaction stays active

The [continuous experimental rule](../continuous_repair/README.md) keeps a fixed H = D+K. D is the sum of squared integer electric readings divided by 108. K is a positive exchange Laplacian. On this four-stock sector with blank collars only moves to neighbouring vacancies contribute. Use zero exterior and balanced divergence. There is no proper neutral subset of the four charges. Summing outward readings over each connected component of nonzero links shows that all four belong to one component. Its edge count is at most the sum of squares. Thus B = diameter/108 satisfies B ≤ D pointwise. This [first-moment argument](../free_records/README.md#why-the-sign-survives) already gives a bound uniform in both size and time.

**A stronger estimate uses the variance at launch.** Write μ and v for the mean and variance of H. Let m bound the number of possible single moves per configuration. For any real b put A = max(B−b,0) pointwise and F = H−b−A. Then

    (H−b)² = A² + F² + AF + FA.

The contribution of the diagonal part of F to the cross term is nonnegative since A(D−b−A) ≥ 0. For each unordered move u,v the remaining cross term divided by g is

    (Aᵤ+Aᵥ)|xᵤ−xᵥ|² + (Aᵤ−Aᵥ)(|xᵤ|²−|xᵥ|²),

where x is the amplitude in the full label basis. A transported minus sign can be absorbed at one end. One move changes the diameter by at most one link. Hence the sum of cross terms is bounded below by −mg/108 on a unit vector. This argument also works with integer circulation on graphs with cycles if the price moments exist. On an infinite flux sector use finite-support vectors first. The hopping term is bounded by 2mg, and truncation converges in the graph norm of D. Since A ≤ D+|b|, the norm inequality passes to that limit.

For a diameter threshold R with h = R/108−μ > 0 set c = v+mg/108. Conservation of both moments gives, at every stop,

    Pr(diameter ≥ R) (R/108−b)² ≤ c + (μ−b)²      for b < R/108.
    Taking b = μ−c/h gives Pr(diameter ≥ R) ≤ c/(c+h²).

[Lean](Persistence.lean) checks the real edge identity and final algebra. The operator argument supplies their hypotheses. For a sharp placement with f squared link units and k distinct vacancy moves, μ = f/108 + kg and v = kg² by summing the squared outgoing amplitudes. The six alternating colour assignments have identical prices and orthogonal outgoing words for each initial move. No measured high-energy tail or tuned shape enters those moments.

| Sharp launch on an arbitrarily large graph | f | k | m | Threshold R | Uniform failure bound |
|---|---:|---:|---:|---:|---:|
| Four consecutive sites on a path, all lower ranks | ≤14 | ≤2 | 8 | 672 | .059428413 |
| Filled three-arm star, at most three gateways per holder and no added circulation | 3 | ≤6 | 12 | 1,400 | .053056704 |

Both apertures exceed the corresponding small test graphs. These bounds exclude unlimited separation at fixed probability as the apparatus grows. They give no useful resolution on the 456-seat path or the Level 1 sphere. The [earlier narrow guarantee](../continuous_repair/QUARTET.md) uses a special launch. Its ramp argument extends to any path with the same excess mean and residual bounds because every nonempty internal gap costs at least 1/108 and at most four moves change the span. Verifying those hypotheses for a new launch remains essential.

For registered v4 one could instead measure the mean work of each switch on fresh copies with the [two matching settings](../../SPEC.md#switching-contacts). In phase units the change at a switch is the new exchange mean minus the old. If their cumulative sum up to every stop is bounded above by W, positivity and the same Gauss argument give Pr(diameter ≥ R) ≤ 108(μ₀+W)/R at every stop. Here μ₀ is the initial mean including the first active matching. This is a conditional first-moment implication. Conservation inside a layer does not supply this bound. The [four-arm counterexample](../switch_work/WORK.md) excludes it for unrestricted priority depth and horizon, even at initial diameter three. The result leaves the specific three-arm star and restricted schedules separate.

**Test of the switch premise.** On the eight-holder star compare both matching signs on fresh copies at each of 1,024 successive boundaries. The [receipt](quartet.json) gives the sampled signs and extrema over all counts. In bridge work units, six times the phase units above, the first switch changes the mean by −4.656834. The cumulative change reaches −5.127320 at count four and +1.688110 at count twelve. These are the minimum and maximum over this test. The first layer by itself conserves its own generator. Replacing the matching changes the quantity whose mean is taken. The [independent sparse evolution](test_persistence.py) checks both extrema at their reported counts using the complete generators. The readings exclude zero cumulative change at every count. They give neither an unbounded-growth result nor an energy supply measured on a controller. Extrapolating the observed maximum to larger apparatus or longer waits would assume the missing premise.
