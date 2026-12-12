# What can two coherent copies imitate?

The sharp and coherent readings of this study are known. This check asks a structural question about their identifiability. It tests the operator on every basis vector and every detector effect, independently of the stopping distribution. It is a verification of an implication, with no discovery or grade asserted from a replay.

## The two preparations

Let |a,b⟩ label the word with red at a and green at b on one blue ring, with a≠b. Encode it by the isometry J into two rings as |a⟩ᴿ ⊗ |b⟩ᴳ. The first has one red among blue, the second one green among blue. This is a comparison of different preparations. Use the same address convention on both. In particular, the uniform translation launch for the parity experiment becomes a coherent sum of ten paired addresses. Two independently translated copies would prepare a different source.

On bond j the two rings receive one shared decision d. The two single-tag actions are permutations Rᵈ and Gᵈ of the addresses. Compare them with the two-colour operator Sᵈ. The registered columns have amplitude +1 and unchanged electric links for every input used here. The powered comparisons assume no unread copy of the path. On each command the check requires

    J Sᵈ = (Rᵈ ⊗ Gᵈ) J.

The right operator preserves the subspace with distinct endpoints. A private detector of the total number of stocks in the two preparations would distinguish them. The identity concerns the specified tag and selector records only.

## Any finite control history

Applying the displayed identity to the empty word and then to each appended command proves it for every finite list. With a coherent control register replace each command by the sum over its mutually exclusive control projectors. The identity holds with J tensored with the identity of that register. Unitaries on the register alone commute with J. Thus arbitrary finite interleavings, branches of different lengths padded by withholds, and matrix elements between any launch and terminal selector states give the same encoded amplitudes. The orthogonal failure outputs agree too. A tail flag may terminate both experiments identically. The infinite geometric comparison follows by the norm bound in the [parity record](PARITY.md).

For the separate continuous comparison define H′=Σⱼ(I−Rⱼ⊗Gⱼ)/2 with exchange selected on each bond. Then JH=H′J, so the unitary exponentials agree by their power series. This is a **joint** generator. Two isolated rings driven by a sum of separate one-body generators would not supply it. For each bond, one coherent control suffices to store the parity of Rⱼ⊗Gⱼ by a Hadamard, the two controlled swaps and a Hadamard. Apply the phase exp(−it) on the odd result and reverse the parity computation. That realizes exp[−it(I−Rⱼ⊗Gⱼ)/2] with the control reset. The exponential of the sum uses the product limit over bonds. The exact finite-list identity applies to every finite product in this limit. A classical shared list has no such interference.

## Mapping the instruments

* **Addresses and order.** Read a from red and b from green. A coherent copy of order uses the same function of these addresses in either encoding. Erasing cross terms by leaving a copy unread therefore gives the same probabilities.
* **Separation and parity.** First record the unordered pair {a,b} without copying the order. On both rings make the same routed transposition of sites a and b. Apply successive adjacent swaps from a to b along increasing indices, then reverse all but the last. Other sites are restored. On this recorded subspace the operation interchanges the two assignments. A shared parity ancilla as above reads its ± signs. On an arbitrary successful selector amplitude the probability at this unordered pair is |ψₐᵦ ± ψᵦₐ|²/2, including any interference. Sum once per unordered pair, including the five opposite pairs. A detector that records which copy occupies each site during this procedure would lose the interference.
* **X and Y.** At one address the no-mark, red and green alphabet maps to (0,0), (1,0), (0,1) in local occupancy bits on the two rings. A comparison across the two copies at that address realizes the sign bases (|10⟩ ± |01⟩)/√2 and (|10⟩ ± i|01⟩)/√2. The zero effect projects on |00⟩. The extra |11⟩ remains inaccessible. This implementation needs a coherent joint reader of the two bits. The individual sign projections can leave the subspace with one mark per ring. The equality is for terminal effects compressed to that subspace. Neither ring alone reads this phase.

These extra preparations, shared coherent control and joint readers are supplied comparison devices. Their equivalence does not generate a pair of independently operating laboratories with the same readings. It places the same correlated operation in the controller. It explains why these observations cannot locate the origin of the interaction without an independent constraint on that controller.

## Verification criteria

The [checker](shared.py) requires equality on all 1,800 sharp commands with their phases, every unordered pair, every detector matrix element, the complete parity and selector-failure distributions at seven settings, and the launch-site sign tables at three exposures. It checks the entire rational stopped distribution by substitution on the two-ring space. For the signal at nonzero exposure it compares an independent matrix exponential with the deposited rounded probabilities at absolute tolerance 2×10⁻¹². A command sending the green ring to a different bond or introducing an extra relative sign must break the identity. The test uses both the Collider and the committed input loader in measure.py. It uses no routines from orders.py or parity.py.
