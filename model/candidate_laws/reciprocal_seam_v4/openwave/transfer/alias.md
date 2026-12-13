# Can three independent arrivals copy the triple’s signed phase?

**Yes. Even one extra half-layer comparison can agree exactly. A binary sign record distinguishes the folded alternatives.** On separate matched preparations the holders ask whether *any* pair of the next disjoint matching reports an odd exchange sign. The predicted probability at the [translating minimum](branch.md) is at most **0.11629** for the exact low triple and at least **0.75** for every folded three-single alternative below.

[Detector](alias.py) · [Probabilities](alias.json) · [Tests and priority replay](alias_test.py) · [Mode amplitudes](../../research/strings/README.md) · [Conserved comparison](../../research/tie_price/BOUND.md)

## A phase ambiguity that persists

Use the zero-field neutral upper and vacancy guide. Choose the origin immediately before the even layer in the aligned description. Each phase is relative to a uniform reference with the same stock. Write

    gₙ = atan(1/n),     Eₙ(p) = 2gₙ − 2 asin(sin gₙ cos p).
    Z = exp(2ip),       λ = exp(−iEₙ),       μ = exp(i(p−Eₙ/2)).

Allow p over a full 2π. Shifting by π changes the branch while leaving Z fixed. The three comparisons are a two-site translation, a complete sweep, and the even layer followed by reading one site farther along. The last comparison is the glide. The [local amplitude calculation](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) gives μ² = Zλ and fixes the sign of μ by continuity from p = 0. Independent groups multiply these three ratios.

Take k = asin √(3/5), E = E₃(k) ≈ .240785. A 2+1 split has total frequency at most 4 atan(1/2) + π < 2π. Three singles can reach 3π. Consider two continuous families with target sum of frequencies 2π + E.

| Single momenta | x interval | Root x | Glide relative to triple |
|---|---|---:|---:|
| π, π+x, k−x | [0,k/2] | .288685620 | −1 |
| π, π+k/2+x, π+k/2−x | [0,π/2] | 1.480914928 | +1 |

The identity E₁(π+x) = π−E₁(x) gives the endpoint sums. The first family moves from 2π + E₁(k) to 2π. The second moves from 3π − 2E₁(k/2) to 2π. Both bracket the target since E₁(k) ≈ .643501 and 0 < E₁(k/2) < E₁(k). The total momenta are k + 2π and k + 3π. Thus both reproduce Z and λ, and every integer product of them, including the translating phase Zλ⁴. The second also reproduces μ.

This is a degeneracy of the **ratios** on exact infinite-guide modes in the independent-fragment limit. Their amplitudes, shapes and resolved individual momenta need not agree. Comparing all detector records would supply more information.

## One extra binary record

On fresh copies of the launch alone, after the same terminal alignment, resolve the swap sign on each even pair as in the [sign apparatus](../calibration/INVARIANT.md#what-the-holders-do). Each pair compares idle with coherent full exchange. Equal occupations always give the even sign. The pairs are disjoint. A receiving observer combines their classical records into one flag, true if any gave the odd sign. No turn or overlapping triple is required after alignment.

For an exact n-tag mode let M count the odd replies and write Bₙ(p) for its mean. With the [relative probabilities](../../research/strings/README.md#finite-relative-norm) set

    hⱼ = j−n/2+it,        A = n²/4+t²,        B = n²/4+(t−1)²,
    dⱼ = j(n−j),         m = B/A.
    Bₙ(p) = n/(A+B) = n/(n²+1) [1 − n cos p / √(n²+sin²p)].

To see this, the left and right transfer vectors (1,1) and (1,m) give every rank j probability 1/(1+m) of even position. Conditional on even, the next rank is immediately beside it with probability m dⱼ/B = dⱼ/A, using the zero-gap entry. This is zero for j=n. So the probability of rank j at the left of an even pair with a vacancy to its right is |hⱼ|²/(A+B). Moving it to the right multiplies the amplitude by wⱼ = (hⱼ−1−i)/hⱼ. Its odd projector gives the factor |1−wⱼ|²/2 = 1/|hⱼ|². Sum over j and use continuity at singular ratios. The last equality follows by substituting t = n cot((p−Eₙ/2)/2)/2 from μ. For the low triple, P(M≥1) ≤ B₃(k) = .116288269….

**All folded triples of independent singles.** Fix the three individual cell momenta, each modulo π. Write their two frequencies as eⱼ and π−eⱼ with 0 ≤ eⱼ ≤ π/2. To exceed 2π requires at least two high branches. Using a low branch at j requires eⱼ > eᵣ + eₛ for the other two indices r,s. This can hold for at most one index. Consequently the entire subspace with total unwrapped frequency above 2π shares two fixed high factors. A degeneracy eⱼ = π/2 can occur only at the remaining factor if the sum exceeds 2π.

Each fixed high factor gives B₁ ≥ 1/2. The probability that both reply even is at most 1/4 by the product of the two fixed factors. This holds even for coherence in the remaining factor. The all-even projector in the separated channel commutes with independent two-site translations. Integrating the bound in the individual momenta preserves it for coherent packets supported in this sector. Hence P(M≥1) ≥ 3/4. This covers all three-single aliases of the low triple with the extra 2π. A decision threshold .43 tolerates absolute probability errors up to .30 under these hypotheses. It does not classify arbitrary admixtures. Within an instrument that already retains only Z, λ and μ, zero extra outcomes cannot distinguish the second example. A single additional binary statistic suffices on repeated copies. This counts the final flag, not the number of holders, individual sign operations or repetitions.

## Keeping the count

The same disjoint signs give a closer comparison even for **unwrapped** products of the specified modes. Set x = dist(p,πℤ) ≤ π/2. Replacing p by x selects the smaller mean. For n = 1,2,

    Bₙ(x) ≥ x/4 − .034n.

Indeed the derivative is n² sin x/(n²+sin² x)^(3/2). Its derivative has the sign of n²−2 sin² x in the interior. The first derivative ends above 1/4 in both cases. It crosses 1/4 once, inside (.2837,.2838) and (.5942,.5943) respectively. The [interval check](alias_test.py) uses the upper endpoint divided by four minus Bₙ at the lower endpoint to bound the maximum deficit. Sum over groups and use the triangle inequality modulo π. At total momentum k every such split has mean at least k/4 − .102 > .11951, above .11629. This covers products and classical mixtures of them. The count need not be conserved or sharp.

The [independent separation theorem](../../research/tie_price/BOUND.md) is stronger in scope. Its conserved Q gives .49616328 on the exact triple and at least .51189572 on **any** independent split at this momentum, with no restriction to the displayed dispersions. It needs additional comparisons on triples. Neither reading has an established conversion into transferable work or a rest energy.

## Finite check on the registered guide

Use release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated probabilities of supplied preparations on the [457-holder priority guide](branch.md#finite-signed-test-and-false-positive). Prepare with the inverse alignment, count matched records including waits and apply terminal alignment on fresh copies. The observer set for the signs is the 22 holders starting at aligned index 220, listed in the receipt.

Truncate the triple to those 22 sites. For the separated alternatives truncate the singles to local indices 0–5, 8–13 and 16–21. Normalize each preparation v. With the same uniform u on all 1,540 triples use the [four phase settings](branch.md#finite-signed-test-and-false-positive) and compare the joint upper reports at local indices 2,10,18 with three variants. Shift every index by two at release, by one after one additional even analyser layer at release, or by zero after seven matched counts. The predecessor sites for each tested output stay in the corresponding preparation window. Thus the finite ratios reproduce the ideal ones for these stops. No long-time finite phase equality is assumed.

| Launch | λ | μ | P(any odd) on v | Mean count on v |
|---|---|---|---:|---:|
| Triple | .971151−.238465i | .720908+.693031i | .105653 | .109934 |
| First split | same | opposite | 1 | 2.100678 |
| Second split | same | same | 1 | 2.066362 |

Every Z is −.2+.979796i. The initial reference magnitude exceeds .00053 in all three tests. With exact weights and absolute errors ε in the position probabilities, the complex ratio error is at most 4ε/(.00053−2ε) for these unit ratios. Each explicit split has one p=π single supported on complete even pairs, guaranteeing an odd reply. The truncated triple’s sign mean differs from the exact mode. The finite check distinguishes these preparations without proving their entire spectral support. An independent priority-order replay checks the seven-count probabilities within 10⁻¹³.

Run from the repository root. Omit `--mounted` to use the deposited source check alone.

    m=model.candidate_laws.reciprocal_seam_v4.openwave.transfer
    .venv/bin/python -B -W error -m "$m.alias" --mounted
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.alias_test"
