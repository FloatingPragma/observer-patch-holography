# Four reports suffice for a total-exchange entropy slope

**No coin is needed.** On one fixed five-sign measurement, a deterministic four-letter report has Shannon entropy slope `(9 ln 2 / 32) δQ` at the uniform reference, insensitive to all three matched redistributions at fixed total Q. Four is the minimum number of report letters on this panel.

[Rule and checks](four_words.py) · [Frequencies](four_words.json) · [Independent forward replay](test_four_words.py)

## 2a · What the holders record

Use the [full sign panel](live_bit.md) at entry 1235, Level 202 r13952, release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups with supplied repeated preparations and sharp sign analysers. The six holders retain the odd signs on 23 and 45, let B act, and one continuing write later retain those on 12,34,56 before A. All five readings use the same copy. The earlier projections preserve coherence within each joint answer. No trial is discarded.

Write odd as 1 and convert those five bits in order to an integer, 23 most significant. Keep the following report as the entropy register.

| Report | Input integers | Blank probability | Score |
|---|---|---:|---:|
| 0 | 0,1,3,4,6,7,16,19,21,23,28,30 | 1/2 | 0 |
| 1 | 2,5,10,14,15,17,18,20 | 1/4 | 1 |
| 2 | 8,12,27,29 | 1/8 | 2 |
| 3 | 9,11,13,22,24,25,26,31 | 1/8 | 2 |

The rule was designed against the measured sign effects. A way to find it is to retain zero, one or two tickets per word in the [integer search](live_bit.md), asking that the three ticket classes have total blank weights 160,80,80 out of 320. Split the two-ticket class into equal halves. The last two reports have equal blank surprisal but must stay distinct for the entropy calculation.

## 1 · Exact identity and minimality

Let Eⱼ denote the four effects at release. Pairing the matrices with the complete [four-dimensional space](crossing_bit.md) of steady differences matched on 1256 at both unprobed cuts gives

    32 Δ⟨E₁ + 2E₂ + 2E₃⟩ = 9 ΔQ.

The mean score therefore weighs the conserved exchange for finite matched changes. At the uniform three-upper blank the negative log probability of a report equals (1 + score) ln 2. Differentiating Shannon entropy proves the stated slope. No relative gains between observers enter.

Every raw probability at this blank is a positive integer multiple of 1/320. Consider any deterministic grouping into at most three nonempty bins. Equal blank sizes have equal derivative weights. With just one size the slope vanishes, and with two sizes a nonzero pure slope would give a deterministic [binary comparison](live_bit.md) of just ΔQ, already excluded by exact integer sums.

For three distinct integer sizes a < b < c, the slope depends on ln(c/a) and ln(c/b). If the logs are rationally independent, both bin changes must vanish individually on the three nuisance directions. Indeed those directions have a rational basis and all effects are dyadic. A surviving exchange slope would again give a pure deterministic bit.

If the logs were rationally dependent, prime factorization would give

    (a,b,c) = k (mʳ, mʳ⁻ᵖ nᵖ, nʳ)

for coprime positive integers m < n, 0 < p < r and integer k. To see this, reduce ln(b/a)/ln(c/a) to p/r. The prime exponents of c/a are multiples of r, so c/a=(n/m)ʳ and b/a=(n/m)ᵖ. The sum in parentheses is odd whether one or both bases are odd. It is at least seven and divides 320, whose largest odd divisor is five. This excludes the remaining case. The test also checks the exponent ranks directly. The minimum concerns the output alphabet of this fixed instrument at this blank.

## 2b · Controls and reach

Applying the rule to the opposite starting cut leaks 145/8 score units per unit of V₀. Omitting 45 gives the different [three-sign experiment](live_partitions.md). The supplied grouping is a classical decision on sharp sequential outcomes. It does not make the four launch effects orthogonal projectors.

On the [full-support pairs](exterior_pair.md) the measured change in mean blank surprisal and the finite entropy difference in nats are

| Direction | Blank surprisal | Finite entropy |
|---|---:|---:|
| F | .00244590 | .00823513 |
| −V₀ | 0 | .00491345 |

The finite entropy difference includes a change of relative entropy to the blank. It need not track exchange. For error ε on each of two mean scores the exchange error is at most 64ε/9. For example ΔQ=1/1024 has a resolved sign for ε < 9/65536. These are resolution requirements, with no finite-count claim. The calibration concerns one total. It does not identify a physical boundary, select this grouping as a regional algebra or measure fixed proper volume.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.four_words` from RER.
