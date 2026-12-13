# Could a coherent combination of split signals imitate the sign record?

**The 24-holder detector separates the prepared low triple from every coherent combination of the specified folded single waves.** Measure the same [exchange signs](guide_alias.md) on the next disjoint matching at release after alignment. Keep one flag if *any* pair answers odd.

| Preparation | Probability of the flag |
|---|---:|
| Low triple, truncated to 24 holders | Between .10636974 and .10636975 |
| Mixture of folded products, each truncated to three blocks of eight | At least .75 |
| Arbitrary coherent combinations of those products and mixtures of combinations | At least 111/1024 = .1083984375 |

This is a comparison of probabilities over fresh copies. It uses a coherent idle arm, a full-exchange arm and erasure of the route label on each pair. The conclusion applies at release after alignment with the stated three blocks. It does not classify each shot or exclude an arbitrary separated preparation at later counts.

For the specified spatially separated blocks, [two occupation readings](occupancy.md) already give a simpler exclusion. The sign comparison tests a distinct observable on the same preparations.

A threshold of .10738 tolerates an absolute probability error of .001 with exact preparations. [Replay](split.py) · [Certificate](split.json) · [Tests](split_test.py) · [Native priority detector](guide_alias.json)

Use aligned indices 1022–1045 on the [2,049-holder guide](guide.json) under release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The supplied inverse alignment and terminal alignment cancel at this stop. The priority replay also checks this directly. Only the prepared copies with neutral uppers against vacancies enter this test.

## Which alternatives does this rule out?

Take any three independent [single waves](../transfer/alias.md) whose two-site phase product Z and sweep phase product λ agree with the low triple at k = asin √(3/5). Each wave is restricted to its own successive eight-site interval, in any assignment. Allow the two glide signs together. No sampling of momenta or choice of coefficients enters the bound.

A folded product has total unwrapped frequency 2π + E₃(k). At least two singles have frequency above π/2 and each gives an odd probability at least 1/2. Restriction to four whole even pairs multiplies the norm and odd numerator by the same cell count. Hence the product’s all-even probability is at most 1/4. This also bounds ordinary mixtures. For coherent sums different wave numbers can interfere inside a finite interval. The following proof gives the third row without assuming their orthogonality.

## Two identities sufficient for a continuum of alternatives

For a single wave vector f on eight consecutive sites beginning at an even site, let A retain the first seven entries. Apply the even turns and retain the last seven entries to define B. Write

    W = (1+i)B − iA,        J = (1−i)A + iB.

The [one-site translation identity](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) gives Bf = μ Af. With h = 1/2 + it the single glide is μ = (h−1)/h. Therefore Wf = ν Jf where ν = (h−1−i)/(h−i). Continuity covers the uniform limit. In this notation the cell multiplier is μν and the sweep multiplier is μ/ν.

For the triple set t = (5+√6)/2, H = −3/2+it, m = H/(H+3), n = (H−i)/(H+3−i). Matching the two products fixes the three glides' product up to sign because its square is Zλ. The product of the other three factors is fixed with the same sign. Write X³ here for the **tensor cube** of a map. Every admitted vector is v = v₊ + v₋, where for s = ±1

    (B³ − s m A³)vₛ = 0,       (W³ − s n J³)vₛ = 0.

These equations hold on each factorized alternative and are linear within each sign. No independence between v₊ and v₋ is assumed.

Let P average the two entries of each even pair in one block. On the one-per-block sector P³ is the simultaneous all-even projector. The [check](split.py) proves the following quadratic form positive on arbitrary pairs (v₊,v₋) of 512-component vectors, with b = 111/1024.

    ⟨v, [(1−b)I − P³]v⟩
       + 512 Σₛ ( ‖(B³−s m A³)vₛ‖² + ‖(W³−s n J³)vₛ‖² ).

On the alternatives both penalties vanish. After normalization this gives the claimed lower bound on the measured flag, including interference between signs. The penalties are proof terms only.

## Arithmetic checks

Expand the two squares using |m| = |n| = 1. Approximate only the phases of the cross terms on a grid of step 2⁻³⁵. Rational bounds for √6 give phase errors below 2⁻³⁴. Each of A,B has norm at most one and each of W,J has norm below 5/2. The operator error is below 2 × 512 × 2⁻³⁴ × (1+(5/2)⁶) < .00002. The two signs occupy separate diagonal blocks for this error.

The rounded matrix has entries on the grid 2⁻³². Subtract I/2048, then use Cholesky only to propose a factor. Check its Gram matrix after rounding the factor to U/2¹⁰ + V/2³⁰, with Gaussian integer entries bounded by 2¹⁸ and 2²⁰ respectively. Each component of each dot product sums at most 2,048 integer products of magnitude below 2⁴⁰. These products and sums fit exactly in binary64. The high square already lies on the target grid. Rounding the other three contributions costs at most three grid units per entry in the sum of absolute component errors. The maximum absolute row sum of the Hermitian residual, including that allowance, is below .0001. Together the errors are smaller than 1/2048, establishing positivity.

For the compact trial the code independently uses integer arithmetic in the basis 1, √6, i, i√6. At rank j multiply the [position factors](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) by the common denominator F(hⱼ)¹¹ hⱼ and clear powers of two. Group triples by which pairs hold their entries, with multiplicities. On each group of size two or eight, the all-even squared norm is the squared modulus of the sum divided by group size. Subtract this from the total norm and divide by the total norm. Rational enclosures of √6 give the stated strict bounds.

**Scope.** Reproducing a few local phase ratios does not imply that a preparation lies in the span used here. Arbitrarily shaped launches, other partitions or a different aperture need separate tests. For a test against general independent fragments using a different packet and a conserved reading see the [breakup threshold](threshold.md). The flag has no calibration to work or mass.

    m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
    .venv/bin/python -B -W error -m "$m.split"
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.split_test"
