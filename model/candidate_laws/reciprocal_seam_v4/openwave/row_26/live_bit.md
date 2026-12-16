# Two consecutive sign panels need a coin

**No deterministic yes/no grouping of the 32 outcomes measures just the conserved increment with nonzero gain.** One independent fair coin suffices. Four performed contact readings are then minimal starting at B, although the final decision can use just three of the answers. The discarded measurement matters.

[Exact tables](live_bit.json) · [Integer search and upper certificates](live_bit.py) · [Forward checks](test_live_bit.py)

## 2a · A four-contact version

Use the [six named holders and matched steady preparations](crossing_bit.md) of entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Compare two steady preparations with identical simultaneous exteriors 1256 at both unprobed cuts. The common exterior can differ from the uniform reference. These are simulated probabilities with supplied repeat preparations and sharp exchange-sign analysers preserving coherence within each result.

1. Before B read odd on 23 and 45. Retain the branch without filtering. Let B act for one continuing write on the same copy, including waits.
2. Before A read odd on 12 and 34. The full panel also reads 56.
3. In order 23,12,34 with odd = 1, say yes on 001, 011, 110. Toss a fair coin on 010 and 100. Otherwise say no. Count every trial.

The uniform yes rate is 7/16. On the four-dimensional matched difference space **Δp = ΔQ/32** for the unprobed [ordered exchange](../row_23/neutral_balance.md). Skipping the 45 measurement retains the same blank but changes the contrast on the [zero-price direction](regional_null.md) −V₀ from zero to −5 per unit of that direction. This is a response coefficient, to be multiplied by the physical preparation difference.

## 1 · Exact search and best gains

Number outcomes lexicographically from 00000 to 11111 in **link order 23,45,12,34,56**, irrespective of the first appointment. Use the receipt's fair tickets divided by two or its rational yes probabilities. The largest positive γ with Δp = γ ΔQ is

| Reading | γ |
|---|---:|
| Fair coin, B first, retaining 1, 2, 3, 4 or 5 signs from the full measurement | 0, 0, 1/32, 1/8, 11/64 |
| Arbitrary yes probabilities, B first | 88691/368544 |
| Arbitrary yes probabilities, A first | 21929/166024 |
| Same rule and gain for either starting cut | 126073/958489 |

The full fair rule gives 47/80 at uniform. For either F or R at ΔQ = 1/1024 the predicted change is 11/65536. Per-rate errors below 11/131072 preserve its sign. An error ε per final yes rate costs at most 2ε/γ on ΔQ. With a supplied randomizer also allow its maximum error per word in each rate. No empirical precision is assumed.

For earlier joint projector P, subsequent turn T and later joint projector H, use P T† H T P. Pull this back through B when starting at A. Sum omitted later answers freely. Omission at the first appointment requires recalculation. Pair each effect and Q with an exact basis of the four changes to get rows rᵢ and q. All matrix entries are dyadic before the integer basis contraction. Every direction is available at small amplitude about uniform.

Choose qⱼ nonzero. For each row record the three residuals qⱼ rᵢₖ − qₖ rᵢⱼ for k ≠ j, plus its signed objective sign(qⱼ) rᵢⱼ. Divide columns by common factors. Group identical rows. A group of m rows can take exactly 0…m tickets deterministically or 0…2m with a fair coin. Split the groups in two, retain the best objective at each residual sum and match opposite sums. On full B-first inputs each half has 4,320 choices for deterministic decisions and 212,625 for fair ones before merging. The zero maximum also rules out negative deterministic gain by complementation. The search checks every fixed subset of earlier measurements, with arbitrary grouping of the later results. Even a fair coin gives zero gain if either B sign is physically omitted. With both B signs but at most one later answer, the retained-three tests including both B signs also give zero.

For unrestricted probabilities pᵢ, solve Σ pᵢ rᵢ = γ q. The code checks each rational candidate and a matching upper bound. Choose a dual column u with qu = 1, orthogonal to the selected fractional rows. Then γ ≤ Σ max(0,rᵢu). Each entry in the table attains its bound. For a common rule concatenate the two sets of coordinates.

## 2b · Which reversal is harmless?

Reflecting the path reverses each block of link labels. The rows on matched differences are unchanged. Interchanging first appointments is different. The B-first fair rule leaks −25/8 per unit of −V₀ when used A first. The common rational rule works if the starting cut, or its randomized distribution, stays fixed between the two preparations.

With independently changing unknown starting cuts and arbitrary common exteriors, even an unrestricted linear score cannot guarantee a nonzero gain. Taking two identical preparations would require its B-first and A-first means to coincide on every steady input. Append the difference of the two panels on all 22 steady directions to each B-first row. The resulting rows have exact rank 17, rising to 18 on adjoining (q,0). Hence the required target is outside their span. This last test allows nonuniform references. At the uniform reference the two blank word laws agree by cyclicity of trace.

The minimum applies to fixed choices of sharp signs and one final decision on one copy. Other analysers and adaptive changes of the earlier intervention are separate tests. No physical clock scale, regional entropy or area follows from this exchange calibration.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.live_bit` from RER.
