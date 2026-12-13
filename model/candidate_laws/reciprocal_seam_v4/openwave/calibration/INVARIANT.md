# Which comparison survives the whole collision?

**A positive sum of exchange signs stays fixed on every complete sweep of the neutral open path, including its two ends.** This holds for any fixed priority order and any number of identical neutral uppers. It explains how the [breakup inequality](../../research/tie_price/BOUND.md) can be used on a finite guide. It does not convert the sign sum to work or a rest energy.

[Local algebra in Lean](Invariant.lean) · [Computed comparisons](invariant.json) · [Collision replay](invariant.py) · [Every order through six holders](test_invariant.py) · [Three moving uppers](TRIO.md) · [Charged counterexample](DETUNE.md)

## What the holders do

Take the [two-pulse preparation](../consensus/HEADON.md). The 44 holders starting at 1557807087 report their own continuing counts from release, waits included. Compare stops 0, 5, …, 60 on separate copies. At each stop first apply the same finite analyser D given below. For the collision it needs 73 extra two-holder operations in six disjoint layers. Count these as detector time. There is no change in the intervening release or the stored record.

On each pair j let Sⱼ be the booked full exchange. Its odd sign has probability ⟨Xⱼ⟩/2, where Xⱼ = I−Sⱼ. Interfere idle with the full exchange and erase the apparatus record of which arm acted. On the zero-field upper and vacancy alternatives the [Collider columns](../consensus/headon.mjs) give the ordinary swap. The [registered comparison](../../SPEC.md#the-local-comparison) is Tⱼ = (I+iSⱼ)/(1+i). Equal occupations stay fixed. No outside record may distinguish the alternatives.

After D, call the parity of the next contact layer A and the other B. On each triple with active bond a and inactive bond b, add the odd probability at a and twice the odd probability at b after a single extra Tₐ. Use fresh preparations. At each **end** add twice the bare odd probability on its exposed bond. On a single-bond path count both ends. Only terminal detectors use this menu. No overlapping signs have to be measured together.

## Why both ends matter

Let dⱼ count neighbouring bonds. The above prescription is the expectation of

    Q_A = Σₐ (2−dₐ/2) Xₐ + Σ_b [(2−d_b) X_b + Σₐ∼b Tₐ† X_b Tₐ].

All terms are positive. The interior is the [alternating triple price](../../research/tie_price/README.md). For related periodic spin-chain conservation laws see [Vanicat, Zadnik and Prosen](https://arxiv.org/abs/1712.00431). Here is a direct check on this open guide.

Let W apply every A visit. To conjugate the b terms by W, pad any missing neighbours of b with identity, giving two turns in all. Conjugation cancels each inverse turn and leaves the **opposite** forward turn. Distant visits commute. On each adjacent pair, expand the two T's using S² = I and Sₐ S_b Sₐ = S_b Sₐ S_b. Both permutations exchange the two ends of the triple. This gives

    Tₐ X_b Tₐ† = T_b† Xₐ T_b + (X_b−Xₐ)/2.

The bare coefficient on a becomes 2−dₐ, that on b becomes 2−d_b/2. Thus W Q_A W† = Q_B. The opposite layer brings the comparison back. Boundary terms are included even when the support reaches an end. The operator identity preserves the full spectral distribution. The sign experiment reads the mean.

The zero space is exactly the common even subspace. First every active odd probability must vanish. The active turns then fix the input, so the inactive signs must also be even. Conversely all those vectors are fixed by every visit. On a fixed number of identical uppers on the connected path this gives the uniform superposition. The signs cannot assign an absolute cost to that number of uppers.

For a scale check put H = Σ Xⱼ on the aligned guide. Then

    (2−√2) H ≤ Q_A ≤ (2+√2) H.

On a triple compare q = Xₐ/2 + Tₐ† X_b Tₐ with h = (Xₐ+X_b)/2. In the one-occupied and one-vacant sectors the three possible minority positions give the same permutation representation. Both matrices vanish on its uniform vector. In an orthogonal plane basis Xₐ and X_b are twice the projectors onto (1,0) and (1/2,√3/2), by taking the two neighbouring differences with their signs chosen alike. Then det(q−λh) = 3(λ²−4λ+2)/4. The all-equal sectors give zero. Each missing triple adds X to Q and X/2 to H. Sum the inequalities. The resulting bound concerns the aligned signs. It supplies no common work conversion.

## From the recorded priorities to alternating contacts

Write pⱼ for the registered priority on bond j, starting at j = 0. Consecutive priorities differ. In sweep m ≥ 0 order the visits using labels

    h₀ = 0,   hⱼ₊₁ = hⱼ + sign(pⱼ₊₁−pⱼ),   label(m,j) = 2m+hⱼ.

On any two neighbouring bonds this gives exactly the same interleaved sequence as repeating the original sweep U. Disjoint contacts commute. Let L = max h. The prefix D takes all visits with labels below L in increasing label order. Every subsequent label uses every bond of its parity. Write V for the two layers beginning at L.

Both D U and V D contain exactly the visits with labels below L+2. In D U the first real sweep supplies all m = 0 and D supplies the rest with labels increased by two. The two orders agree on each bond and each neighbouring pair. Move each successive visit to its position in the other list. Every crossing is disjoint. Hence

    D U = V D,       U† (D† Q_A D) U = D† Q_A D.

These labels sort the algebra. They do not set elapsed time. A common scalar field phase per matching can be stripped on this fixed sector. A position-dependent phase during idle contacts would invalidate the sorting argument. Likewise the result assumes every sweep uses the same order, with no measurements between visits. The [Lean file](Invariant.lean) checks the local turns, incidence sum, neighbouring order, prefix arithmetic and transfer conditional on the displayed intertwining. The layer assembly and reordering argument here are informal.

## What would falsify the comparison?

The four cases use the same detector at every stop. The free control changes only the phase applied to a doubly occupied contact from 1 to −i. Entries after Q are maximum minus minimum over the 13 stops. Every computed gap and adjacency frequency also matches the [Collider collision](../consensus/headon.json).

| Launch | Q | Registered range | Omit ends | Omit D | Free range |
|---|---:|---:|---:|---:|---:|
| Inward π/4 | 3.430143 | <10⁻¹¹ | .017215 | 1.264745 | .974456 |
| Outward π/4 | 3.573650 | <10⁻¹¹ | .781977 | 1.415202 | .003861 |
| Inward π/6 | 1.934577 | <10⁻¹¹ | .009685 | .734599 | .398304 |
| Outward π/6 | 2.309743 | <10⁻¹¹ | .558327 | 1.153315 | .005339 |

An absolute uncertainty ε per odd probability gives an error at most [3(N−2)+4]ε per Q for N holders and exact analyser operations. On 44 holders ε = .001 suffices to separate both inward free ranges from zero. The small outward ranges require higher precision. The [switch work](../consensus/FLIGHT.md) stays nonzero on the very same preparations. Equating Q to the generator of the next active matching would contradict those readings.

On the longer 457-holder guide the prefix has 2,168 turns in 17 layers. Its inverse is a supplied preparation operation. A neutral inverse turn is three forward turns since T⁴ = I. One registered sweep costs seven local counts. [Direct unconverted positions](RELEASE.md) and the [finite bound](TRIO.md) test this schedule at the same stopping counts. The [one-marker reduction](RESPONSE.md) gives a separate check and a limited extension to electric detuning.

[Replay and source hashes](README.md#replay)
