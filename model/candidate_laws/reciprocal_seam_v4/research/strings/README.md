# How far apart do moving tags get?

**The [coherent tie](../ties/README.md) admits travelling groups of any finite size on an alternating path.** Tag order stays fixed. Gaps can grow arbitrarily large, with exponentially decreasing probability in the modes below. At the fastest point of the nine-tag family the mean span is about 25.46 sites. Only about one attempt in 4,676 finds all nine tags consecutive.

[Amplitudes and exact fractions](study.py) · [Direct gate checks](test_study.py)

## Observer comparison and scope

Number an infinite path by integers. On the first matched visit activate bonds starting at even sites, then bonds starting at odd sites. Repeat that pair of visits. On fresh preparations the holders compare terminal vacancy or single reports, in order along the path, with all gaps retained. Ask for the distance between the first and last occupied sites plus one, or the probability of finding at least 2L vacancies between the jth and next occupied sites. No intermediate location record is made.

The two equal-load inputs stay fixed. On a single and vacancy use stay amplitude a = (1−i)/2 and exchange amplitude b = (1+i)/2. Singles cannot pass one another. This gives the same positional rule for any ordered internal labels, including a coherent superposition of such labels, **provided** all moves have these amplitudes and no extra path record or relative phase. Neutral uppers on a field-free path give a direct example. Applying the result to charged tags requires proving these conditions with links, funding and exterior included. The infinite alternating path, repeated visits and correlated preparation are assumptions. No archived sphere, nine-site camera, rest energy, colour selection or breakup price follows from this calculation.

## Direct construction from two neighbouring sites

Let x₁ < … < xₙ be integer sites with N occupied positions. Parameter t is real. Define

    H = −N/2 + it,     hⱼ = H + j,     F(h) = h(h−i)
    wⱼ = (hⱼ − 1 − i)/hⱼ,       zⱼ = F(hⱼ−1)/F(hⱼ)
    fⱼ(2l+p) = zⱼˡ wⱼᵖ,        p ∈ {0,1}
    ψ(x) ∝ ∏ⱼ fⱼ(xⱼ).

Use the nonsingular expression below at zero denominators. A single occupied endpoint on an even bond gives factors a+bwⱼ and b+awⱼ at the even and odd outputs after removing zⱼˡ. Set

    μⱼ = b+awⱼ = (hⱼ−1)/hⱼ,     a+bwⱼ = (hⱼ−i)/hⱼ.

Since zⱼ(a+bwⱼ) = μⱼwⱼ, each output is μⱼ times its input function evaluated one site to the left. If both endpoints are occupied the gate is identity. The product of the two single-site answers still works precisely when

    wⱼ₊₁ = (a+bwⱼ)(b+awⱼ₊₁).

This reduces to wⱼ₊₁ = (1+iwⱼ)/(2+i−wⱼ), satisfied by hⱼ₊₁ = hⱼ+1. All active bonds are disjoint. This checks every configuration, including arbitrarily long runs of adjacent tags.

Write ψ(x−1) for translating *every* argument by −1. The even layer gives μψ(x−1) with μ = ∏μⱼ = H/(H+N). By translation the odd layer next gives μ²ψ(x−2). Thus the cell multiplier Z and two-visit multiplier λ are

    ψ(x+2) = Z ψ(x),     Z = ∏zⱼ = F(H)/F(H+N)
    U_odd U_even ψ = λψ,     λ = μ²/Z = H(H+N−i)/[(H+N)(H−i)].

Both multipliers have unit modulus. The quasiphase is defined modulo 2π. It does not by itself price the excitation. For packets on a single branch, with cell wave number K = arg Z, the group velocity in sites per two visits is

    −2 d(arg λ)/dK = 2(2t−1)/(N²/2 + t² + (t−1)²).

The speed peaks at 2/√(N²+1) for t = (1±√(N²+1))/2. Both points have Z = −1. The t = 1/2 mode has Z = 1 and λ = ((N−i)/(N+i))².

## Finite relative norm

For j from 0 to N put uⱼ = hⱼ/hₙ, vⱼ = (hⱼ−i)/(hₙ−i) and R = (hₙ−i)/hₙ. Write xⱼ = 2lⱼ+pⱼ and let the intervening vacancies be gⱼ = xⱼ₊₁−xⱼ−1 = 2kⱼ+eⱼ with eⱼ in {0,1}. Collecting powers in the product above and cancelling a configuration-independent ∏₁ⁿ⁻¹ vⱼ gives

    ψ(x) = Zˡ¹ v₀ᵖ¹ R^(Σ pⱼ) / √D
           × ∏₁ⁿ⁻¹ (uⱼvⱼ)^kⱼ [uⱼ if pⱼ=0 else vⱼ]^eⱼ.

This expression is continuous for every real t, including t = 0 or 1 at even N. The gate identities extend there by continuity. To compute the norm D take x₁ in {0,1}, summing over all remaining gaps. Define

    A = N²/4 + t²,   B = N²/4 + (t−1)²,   m = B/A
    dⱼ = j(N−j),   αⱼ = |uⱼ|² = 1−dⱼ/A,   βⱼ = |vⱼ|² = 1−dⱼ/B.

Each gap has αⱼβⱼ < 1. For each choice of the two successive parities the gap sums over kⱼ as a geometric series. The transfer from parity pⱼ to pⱼ₊₁, including the factor mᵖʲ for the current tag, is

    Tⱼ = [[αⱼ,1],[m,mβⱼ]] / (1−αⱼβⱼ).

An even gap flips the parity. An odd gap keeps it. The terminal vector (1,m)ᵀ is a right eigenvector of every Tⱼ with eigenvalue B/dⱼ. The initial row (1,1) is a left eigenvector with the same eigenvalue. Therefore

    D = (1+m) ∏₁ⁿ⁻¹ B/dⱼ.

The integers kⱼ are independent geometric counts, also independent of the parity pattern. In particular

    P(gⱼ ≥ 2L) = (αⱼβⱼ)ᴸ.

## Compactness and normalizable packets

For the mean number of vacancies, 2kⱼ contributes 2αⱼβⱼ/(1−αⱼβⱼ). The odd-gap probability follows by retaining the diagonal of Tⱼ between its left and right eigenvectors. This gives (αⱼ+m²βⱼ)/[(1+m)(αⱼ+m)]. Adding and simplifying gives E[1+gⱼ] = 2AB/[(A+B)dⱼ]. For contiguous occupancy the two possible starting parities have unnormalized weights m^floor(N/2) and m^ceil(N/2). Thus, writing Hₖ for the kth harmonic number and C = ((N−1)!)²,

    mean inclusive span = 1 + 4AB Hₙ₋₁ / [N(A+B)]
    contiguous probability, odd N  = C / (AB)^((N−1)/2)
    contiguous probability, even N = 2C / [(A+B)(AB)^(N/2−1)].

| N | Mode | All consecutive | Mean inclusive span |
|---:|---|---:|---:|
| 3 | Stationary, t = 1/2 | 16/25 | 7/2 |
| 3 | Fastest | 8/45 | 11/2 |
| 9 | Stationary, t = 1/2 | 416179814400/7984925229121 | 33721/2520 |
| 9 | Fastest | 321126400/1501725251601 | 7129/280 |

At t = 1/2 the gaps themselves are independent geometric counts with ratios ((N−2j)²+1)/(N²+1). At either fastest point A+B = N²+1 and AB = N²(N²+1)/4. These table entries describe the relative distribution at specified momentum. They are also limits for packets narrowed to that momentum.

A single mode is normalized only in relative coordinates. For a finite total norm choose an interval of t on which K is one-to-one modulo 2π and a square-integrable envelope c(K) of unit norm with measure dK/(2π). Superpose the cell-normalized modes with this envelope. The first cell coordinate appears only in exp(iK l₁). Summing probabilities over it by Fourier orthogonality gives the weighted average of the relative laws with weights |c(K)|². At every period λ changes only the phase of each coefficient. The intermediate even layer translates the relative comparison by one site with an additional phase, leaving the gaps unchanged. On any compact such interval, the probability that **any** gap reaches 2L vacancies is at most Σⱼ sup(αⱼβⱼ)ᴸ, uniformly in the number of visits. This proves persistence of relative localization for these prepared packets. A generic sharp contiguous launch need not remain in this family.

As a control, replace the tie gate by a full exchange with certainty. Two tags initially at −1 and 0 each face a vacancy on the first visit and continue apart. Their intervening gap after k visits is 2k. Order preservation alone does not bound their range.

## Replay

Run from the research root. The tests sum all local incoming alternatives for selected output configurations, check both layers, independently sum the 2ᴺ parity patterns and their geometric tails, and compare compactness with exact fractions. They include the singular limits and a numerical velocity check.

    m=model.candidate_laws.reciprocal_seam_v4.research.strings
    .venv/bin/python -B -W error -m "$m.study"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_study"
