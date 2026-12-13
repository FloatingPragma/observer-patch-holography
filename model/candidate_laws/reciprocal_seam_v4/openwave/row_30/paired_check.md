# What if the neutral orders depend on where the charge starts?

**Two carrier tests suffice even for correlated preparations.** One test at count one can be fooled. A constructed launch passes that test perfectly, agrees on a central charge reading after two counts and misses the same reading after four counts by over .028.

[Tests and control](test_paired_check.py) · [Original carrier calibration](neutral_clock.md) · [Charged motion](README.md)

## Compare the pattern twice

Use the [same ten holders](neutral_clock.md#the-measurement) from 1207 to 1237 on Level 4. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` supplies the path. These are simulated follow-ups with the same alternating electric backgrounds, fixed exterior, clock alignment and exchange visits. Allow arbitrary mixtures and correlations among cell, internal position and the nine neutral ranks. Use reproducible preparations on separate copies at every stop.

1. At release and after the first local count measure the fraction outside the five-cell carrier with adjacent amplitude ratio −exp(ik). Sum over the two internal positions. Call these losses d₀ and d₁. Align neutral orders and electric writes as in the original test.
2. At release also check the intended internal ray Z, X or Y, with failure rate r. Repeat the certification for each distinct launch.
3. On fresh copies take the later charge readings. An effect may act on the aligned lower placements, leaving the ordered neutral labels unread. No intermediate detector acts on the copies used for motion.

**Adjacent alternative.** For each of the four neighbouring cell pairs read the normalized port with ket |j⟩+exp(ik)|j+1⟩, counting arrivals outside the pair as misses. Use corresponding internal positions across those cells. Alignment uses two whole exchanges with their writes for the displaced lower. The four unconditional port effects sum to half the five-vertex path Laplacian after removing the carrier phases. Its eigenvalues are 1−cos(mπ/5) for m=0,…,4, by the cosine modes cos((j+1/2)mπ/5). The zero mode is the carrier. At either stop divide the sum of port rates by 1−cos(π/5) to upper-bound the loss. This version needs coherent comparisons on neighbouring cells only.

## What these rates imply for a later detector

Write A for the carrier projector, B for that projector pulled back through the first visit, and P for the neutral equal-amplitude projector at fixed inventory. Each acts as identity on any unused factors. Both A and B commute with P. The internal rotation at count one is common to all cells and the controlled neutral rotations are Vⱼ. Thus the overlap map between the ranges of A and B is the average of the Vⱼ or its adjoint, times the identity on internal position in aligned bases. On I−P its norm is at most s=√(1−284/6400) by the [integer bound](test_neutral_clock.py).

For two isometries spanning the respective ranges on that complement, concatenate their columns. Their Gram matrix has identity diagonal blocks and off-diagonal norm at most s. Its largest eigenvalue is at most 1+s, and its nonzero spectrum equals that of A+B on the complement. Consequently

    2I − A − B ≥ (1−s)(I−P),
    w = probability outside P ≤ (d₀+d₁)/(1−s) ≤ 44.565(d₀+d₁)

This remains valid when both losses vanish. No independence of the input factors enters.

Every visit preserves P and its complement. On P the charge moves exactly as on the original guide. An aligned charge reading ignores cross terms between sectors. The weight w can cost at most w in probability. Inside P, the probability of failing the joint carrier and ray test before normalization is at most d₀+r because these tests commute. The trace distance from a pure target is at most the square root of its failure probability. Thus the total error in **any later unconditional charge probability**, without growth in elapsed counts, is at most

    w + √((1−w)(d₀+r)).

The formula includes w=1 by the trivial probability bound. It extends to classical mixtures of upper counts with one uniform vector per population. It does not bound a selected frequency directly or an apparatus reading neutral labels. With every measured failure bounded by 10⁻⁹, the probability error is below .000045 for global carrier checks or .000151 if each local port rate is bounded by 10⁻⁹ instead. These are sensitivity requirements including all measurement errors.

## Controls

* **Unread cell mark.** A record fully distinguishing the starting cell makes the reduced preparation block diagonal in cells. Count one never changes cell. At both stops the projection probability is 1/5, independent of cell weights and neutral order.
* **One check can be fooled.** Launch Z with one upper and the usual spatial amplitudes. In cell j use the neutral vector Vⱼ†c with cₐ=(−1)ᵃ/3 on ranks 0…8. The first matching clears the rank dependence exactly. The carrier passes with probability 37/45 at release and one at count one. At f=−1, k=0 the central Z probability agrees with the uniform preparation at count two. At count four it is .166865128 versus .199750014. The separation exceeds .028 at both backgrounds for k=0 and .1. No claim of unique microscopic preparation follows even from exact carrier and ray checks.

## Another check if neutral signs are accessible

Choose a pair of neutral ranks uniformly among 36 and ask for the odd swap sign. The probability p gives **w≤8p**, even if the neutral order depends on the charged position. This needs the calibrated pair comparison, including routing for distant ranks. It can be made after resolving the lower position since the sector projector commutes with that question. This checks the neutral contribution separately from the carrier and ray tests.

Indeed Δ=Σ(I−S) over rank pairs is 72 times the average odd effect. On r-subsets of nine positions the constant vector has eigenvalue zero. For a fixed m-subset D let f_D indicate that D is contained in the occupied subset. Counting exchanges gives

    Δ f_D = m(10−m) f_D − (r−m+1) Σ_{a∈D} f_{D minus a}.

With m from zero through r these functions span, since the final level contains every point indicator. All nonconstant eigenvalues are at least nine. The [integer test](test_paired_check.py) verifies the resulting polynomial projection for one through four uppers, with the other cases obtained by complementation or a one-dimensional order space.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_paired_check" "$p.test_neutral_clock"
~~~
