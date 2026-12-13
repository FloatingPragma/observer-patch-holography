# Can the guide carry a singlet and still show the close pair?

**A singlet of the whole experiment can carry the moving pair reading. Every three active colours then fail the local determinant test with certainty.** The two tests concern different groups of observers. This construction needs many held colours and a joint detector. It gives a control for interpreting a close signal in [the signed ten](../row_13/rank_gap.md).

[Integer examples and exterior](relational.json) · [Calculation](relational.py) · [Checks](test_relational.py) · [Finite wall proof](walls.md)

## One comparison that blocks direct transfer

For a common SU(3) colour chart, two fundamental colours cannot by themselves make a singlet. Even invariance under diagonal rotations requires equal counts of all three names in each surviving word. Three can form the alternating determinant. On two adjacent members of that determinant measure the odd sign of the full exchange. It occurs with certainty. On the symmetric two-marker input it never occurs. The [registered visit](../../SPEC.md#the-local-comparison) therefore gives phase −i on the first pair and +1 on the second.

This invalidates a direct transfer of the symmetric contact rule to a determinant. The [changed phase control](walls.md#the-address-reading) gives .504267 close at count 160 on the two-marker packet. That number concerns the control only. It predicts no three-member breakup probability.

## A different experiment with a shared reference

Use the 200 holders 4174 through 175 in [path order](../rest_reference/step.json), Level 4, seed 2026120113, release 20261203-electric-seams-v1. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Only the contacts and priorities come from the archive. This is a prepared follow-up on fixed exterior with faces parked.

All N active holders have charge +1 in thirds, with zero internal readings. Keep the [balanced exterior](polarized.md#the-same-200-observers) and add 396 held colours and 132 held lowers. Removing the path edges leaves a component of 5,068 holders with 4,828 unused. Take its first 528 unused holders in increasing order, a lower every fourth. Route the extra charges on the breadth-first tree rooted at the component minimum, taking neighbours in increasing order. The calculation verifies every outward sum. The result uses 400 held colours and 200 held lowers. Their electric contributions are common across the alternatives.

Pair the held colours in increasing address order. The first two pairs, (58,59) and (60,62), are distinguished. For each possible marked pair S among the N active positions, match S to these two held pairs and the remaining positions to the other held pairs. Form a product of N alternating determinants, each on one active holder followed by its matched held pair. Sum over all such bijections and normalize, giving column Jₛ. Every term is invariant under a **common** SU(3) rotation. An active exchange τ sends Jₛ to J_{τS}. There is no electric write.

The columns overlap. Their Gram matrix G has entry 1 for the same pair, 1/3 for one shared position and 1/6 for disjoint pairs. Here is a direct derivation.

* A normalized determinant pairs one colour with its dual in the alternating space of the two held colours. The sum over assignments symmetrizes the active factors in S and its complement separately. Tracing out the held pairs thus gives the product of the two normalized symmetric projectors. This follows by starting with products of maximally paired bases and applying the two permutation averages, which are orthogonal projections.
* Exchanging one or two chosen factors across those groups converts one column to the other. The expectation of swapping two equal-sized parts of a product is the trace of the product of their marginals. A one-site marginal is I/3 and a two-site marginal is the symmetric projector divided by six. For example each normalized symmetric projector is the uniform average of identical pure factors over unit colour vectors, by invariance on the irreducible symmetric power. Taking marginals gives the same average on the retained factors.
* With B the position-by-pair incidence matrix, G = I/2 + BᵀB/6 + 11ᵀ/6, where 1 denotes the all-ones column. This proves positive definiteness and commutation with all position permutations.

Thus W = J G⁻¹ᐟ² is an isometry and every registered turn on these colours acts on W exactly as on the two occupied positions of the neutral guide. This holds also during the supplied inverse prefix and at partial sweeps. Omitting the orthogonalization would already spoil perfect discrimination at release. The integer checks use three active plus six held colours, then four plus eight to exercise disjoint pairs.

## What the observers can ask

Prepare W applied to the [same spatial launch](walls.md#the-address-reading) for each kick. At any matched continuing count including waits, read the orthogonal joint projectors onto W|S⟩ on all active and held colours, with the outside result counted as a miss. They are fixed before the flight and independent of age. For ideal encoding the outcomes are exhaustive. These are relational addresses. Every active site is occupied. Each individual colour is uniformly distributed by the common symmetry.

On this reader the [finite bound](walls.md#turning-a-finite-launch-into-a-lifetime-bound) transfers unchanged. The two reported addresses are within four links with probability above .99643 at **every** chosen count. The close score moves by over .22 links in opposite directions from release to count 160 for the two opposite kicks. The spatial tolerance and schedule assumptions are those of the neutral experiment. This requires coherent preparation across the held references and a supplied joint comparison. Alternatively the mean of each projector can be reconstructed in principle from trusted local colour tomography on fresh copies, since products of local Hermitian bases span all Hermitian comparisons. No efficient implementation or sampling accuracy is assumed.

On separate copies ask whether **any specified three active holders** pass a local determinant test. At least two of those holders have the same role in each Jₛ, belonging either to S or to its complement. Their exchange fixes that column. The three-way alternating projector therefore kills the column. It kills their entire span, including every evolved input, regardless of which triple is tested. This rules out a local three-colour singlet reading even when the global singlet and the compact signal are both exact within their stated scopes.

## Why so many held colours?

Within embeddings of the **full two-position space** intertwining every active swap and using only additional fundamental colours and colourless spectators, 2N held colours are necessary. The uniform position vector is fixed by every active permutation. Its nonzero image must be symmetric on the active sites. Some contraction with N equal active colour vectors must be nonzero, since pure powers span the symmetric space by polarization. Rotate that vector to colour 1 using the common symmetry. A word with all N active colours equal to 1 must therefore occur. Diagonal invariance forces at least N copies of each other colour in the whole experiment. This bound concerns the stated class of encodings. It gives no minimum for a selected packet or an apparatus supplying other representations.

The test shows how an extensive reference can produce an invariant moving reading. It does not derive self-assembly, local confinement, a separation price or the independent choice of the release interaction.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$m.relational"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_relational"
~~~
