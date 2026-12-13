# How can two neighbours certify a colour contact without assuming its form?

**Nine product launches are enough, and fewer cannot suffice in the class below.** Ask whether the partners still have the same two colour names between them. Use two common choices of colour basis. The test never asks which holder received which name. Exact agreement forces each local amplitude operator to be a linear combination of doing nothing and interchanging the two inputs.

[Measured questions and controls](two_charts.json) · [Source calculation](two_charts.py) · [Checks](test_two_charts.py) · [Finite errors](chart_margin.md) · [What persists and what moves](../row_04/two_colours.md)

## One visit, nine preparations

Use the [registered contacts](../../SPEC.md#switching-contacts) between 16 and 12, then between 0 and 16, on Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the contacts and priorities. On fresh simulated trials test each active pair separately at its own visit, with the third holder in colour 1. Keep fluxes −1 and −2 in thirds fixed by the all-positive loads. Both electric prices enter the calculation.

Use subscripts 0, 1, 2 to index the three colour singles, e₀, e₁, e₂. The second basis is fⱼ = Σₖ exp(2πijk/3) eₖ/√3. Each pair uses the same basis on both sides. A common overall phase can give the rotation determinant one. Prepare ordered pairs from the following list.

| Basis | Equal labels | Different labels |
|---|---|---|
| e | 00, 11, 22 | 01, 02 |
| f | 00, 11, 22 | 01 |

Ask both holders for the names in the chosen basis after one visit. An outcome outside the two prescribed names including multiplicities is a failure. Count any missing or out-of-code output as a failure too. For each equal pair the registered probability of the original answer is one. For each distinct pair the two orders each occur half the time. In the receipt the three columns are same order, reversed distinct order and failure, in billionths. A fair random whole swap passes every one of these frequencies.

Only the zero failure rates enter the theorem. They hold algebraically on v4 because the full interchange S commutes with every common basis rotation, the two colours have the same electric charge, and the turn here is exp(−5i/108) times the two-projector rotation in the [rule](../../SPEC.md#the-local-comparison). The test compares **colour names**, a stronger demand than retaining electric charge. The ability to prepare and read the two bases is supplied. A common gauge rotation alone does not imply the nine agreements.

## What exact agreement forces

Allow an arbitrary local trace-preserving quantum channel on the nine input directions, fixed across the settings. All effects of unused apparatus and unobserved outputs can be included in an isometry V. The input is a pair of singly occupied three-colour ports. Require no label-dependent change of channel and no success filter.

1. Each of the six equal inputs u must leave as u ⊗ aᵤ for a unit apparatus vector. Any equal input in one chart has nonzero overlap with every equal input in the other. Isometry forces all six apparatus vectors to coincide. The six inputs span the symmetric subspace. Indeed the three ordinary diagonal vectors are independent. On the remaining symmetric entries 01, 02, 12 the Fourier diagonal columns give a nonsingular Fourier matrix up to scaling, since the index sums are distinct modulo three. Thus V acts as identity tensored with one vector a on the symmetric subspace.

2. For each of the three distinct-label settings j, let sⱼ and dⱼ be the normalized sum and difference of the two orders. The tested input is (sⱼ+dⱼ)/√2. Exact agreement and step 1 give Vdⱼ = dⱼ ⊗ bⱼ + sⱼ ⊗ cⱼ with ‖bⱼ‖² + ‖cⱼ‖² = 1. Across charts the symmetric overlaps have magnitude 1/3, and the antisymmetric overlaps have magnitude 1/√3 by the sum and difference of two distinct cube roots divided by three. Therefore for either ordinary setting j and the Fourier setting k,

       1 ≤ ‖bⱼ‖ ‖bₖ‖ + ‖cⱼ‖ ‖cₖ‖/√3 ≤ 1.

   Equality in Cauchy forces both c vectors to vanish. Preserving the complex inner product now gives bⱼ = bₖ. The first two difference vectors are independent and the last has a nonzero component along the missing 12 difference. They span all three antisymmetric directions.

3. With P± = (I ± S)/2, the entire isometry is therefore V = P+ ⊗ a + P− ⊗ b. Taking any apparatus component gives a linear combination of I and S. This proves the contact hypothesis of the [three-holder comparison](choice.md#what-a-conserved-reading-on-two-contacts-would-force), even if the apparatus keeps partial information about the exchange sign. The theorem leaves ⟨a,b⟩ free.

## Why nine, and why two charts?

For any fewer than nine fixed pure input vectors on this pair without a helper system, choose a unit ray perpendicular to all of them. Reflect its sign and keep its complement fixed. This unitary passes exactly the same unordered tests as identity on those inputs. The one-dimensional negative eigenspace cannot occur for a unitary in the span of I and S, whose two possible eigenspaces have dimensions six and three. The receipt also exhibits a reflection for each omission in this list. Its omitted failure probability is at least 4/9. This lower bound counts distinct pure preparations for a single use of the unknown contact. It leaves ancillas, multi-use strategies and tests requiring other output frequencies outside the claim.

One basis alone admits a sign change only on the antisymmetric 01 direction. That control passes all nine ordinary product inputs. It fails on Fourier 01 with probability 4/9. Conversely, idle, full transfer and partial transfer all preserve the unordered counts in both charts. The [separate motion records](../row_04/two_colours.md) distinguish them. Generalization to repeated contacts requires the local property on each visit, including after any relevant history. Exact probability statements here follow from the specified turns. A finite sample with no observed failures needs the [error analysis](chart_margin.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.onset
.venv/bin/python -B -W error -m "$p.two_charts"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_two_charts" "$p.test_chart_margin"
~~~
