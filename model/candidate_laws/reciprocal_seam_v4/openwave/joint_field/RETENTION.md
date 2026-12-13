# Two counts with field feedback

[Experiment](README.md) · [Archived paths and one-count bound](PROTECTED.md) · [Previous fixed-exterior case](../../research/observer_clock/GROUPS.md) · [Outward rounding](retention.py) · [Eight bounds](retention.json)

**Even letting the field evolve between these contacts, the original charge class and three connected triples survive together with probability below .3863 under the preparation below.** This is an upper bound. Comparing it with the earlier upper bound of .377 gives no evidence of an improvement. The actual joint retention could be lower.

## The observed event

Use the [two ten-holder layouts](../../research/repair_geometry/contacts.json) in the same archived camera window, on fresh preparations. Their owner keys are in the receipt. Index each from 0 to 9 *within the layout*. Start with three groups 012, 345, 678. The charge of a colour is +1. Start with one upper and one lower at each of the pairs 0–9 and 3–6. Read the initial companion class at 9. Allow any colour words, phases and superpositions of the orders at 3 and 6. Compare a terminal record after two matched counts. Keep all launches.

Use connectivity in the selected ten-holder tree only, excluding routes through the held exterior. Allow any companion of that initial class and any partition of the other nine into three connected triples with one weak member and two colours each. As in the [range enumeration](../../research/observer_clock/groups.py), every alternative to companion 9 requires the triple {0,1,9}. It retains two weak members at both counts. The remaining partition is forced.

Denote contacts 0–9, 6–8 and 3–6 by A, B and C respectively. A and B act in the first comparison. If 4–5 also acts it interchanges colours only. The second comparison uses C and 0–1. The latter preserves the weak count in 012. A must keep the original class. Conditional on this, the grouping fails precisely when B transfers the weak member from 6 to 8 and C then brings a second weak member into 678. This failure is distinguishable at the end by the weak content at 8 and the groups. No intermediate detector is inserted. The two initial charges q at 6 are distinguishable through site 3 before C and through site 8 on the failing branch. The first class change is distinguished by site 9. The failure probabilities therefore add for coherent inputs as well. The same argument holds for coherent colour orders because the failing transfers are injective on the words and the independent internal permutations are unitary.

## A bound using only second moments

Let X be the oriented electric reading entering a contact, Δ the charge at its second end minus the first. At fixed X the swap on the sharp branch has

    d = Δ(X+Δ/2)/108,    w² = g²+d²,    T = g² sin²(w)/w².

For g = π/4, T ≤ 1/2. The sinc decreases up to π and afterwards g²/w² ≤ 1/16. By the [squared sinc inequality](PROTECTED.md#a-bound-even-with-unknown-field-fluctuations) the deficit from 1/2 is at most (π²/48)d². Define δᵢ using this bound averaged on the incoming branch. For C take the **unnormalized** second moment on the branch with A staying and B transferring. These moments can be checked destructively on separate copies. They may be bounded by an unconditional moment because the branch selectors before C commute with its electric reading.

Let s be the probability of A staying, b that of A staying and B transferring, and c that both transfers B and C occur with A staying. For fixed incoming field the two disjoint first gates factor. Averaging over any correlated incident electric readings gives

    s ≤ 1/2 + δ_A
    b ≥ (1/2)(1/2 − δ_B)
    c ≥ b/2 − δ_C
    P(pass) = s − c ≤ 3/8 + δ_A + δ_B/4 + δ_C.

The bound for b uses the pointwise lower bound 1−T_A ≥ 1/2. The [last inequality](Records.lean) requires no independence of field readings between visits. This is the version to use with a differently prepared field or measured moment limits.

## Conditional numerical application

Assume the complete chart has 0 ≤ K = h² C_face A_area⁻¹ C_faceᵀ ≤ I, with link diagonals ≤ D = 4/15. Use zero mean initial magnetic flux and a displaced c5 field in each charge branch. Its electric variance is at most V = 18√(3D) by [spectral averaging](PROTECTED.md#a-bound-even-with-unknown-field-fluctuations). Take the charge-balanced tree mean E₀ with zero exterior entries. The entire transverse field evolves. Other material contacts are held. The two actual strict links have [alternate routes](PROTECTED.md#both-strict-links-lie-on-circuits-in-the-full-camera). They cannot be treated as bridges of the full field.

For initial companion charge p and charge q at 6, each in {0,−3}, summing the charges on one side of the relevant cuts gives

| Contact | Initial mean | Δ on the tested branch |
|---|---:|---:|
| A | −p | 2p+3 |
| B | −1 | 1−q |
| C | −(q+2) | 4+q |

For A and B use V+(E₀ᵢ+Δᵢ/2)². For C compare its incoming reading to one freely evolved field step. The free mean is (I−K)E₀ and the variance remains at most V. Since K² ≤ K the mean shifts by at most √D ‖E₀‖. During the first generator E_C is unchanged, and the exchange commutes with Φ. Integrating the flux equation and then applying the magnetic factor gives the exact difference from free motion

    E_C(1) − E_C,free(1) = − Σₛ K_Cs ∫₀¹ (Eₛ(t)−Eₛ(0)) dt,    s in {A,B}.

Only A and B can write current. On the indicated pair subspaces the exchange commutator with Eₛ has norm g|Δₛ|. Thus the operator difference at internal parameter t has norm at most tg|Δₛ|. With |K_Cs| ≤ D the following bounds the shifted root mean square, including the first interaction,

    √[ V + ( |E₀_C+Δ_C/2| + √D ‖E₀‖ )² ] + D (g/2) (|Δ_A|+|Δ_B|).

Square it to bound the moment for C. The [calculation](retention.py) rebuilds the range partitions and fluxes, checks the actual two matchings, and rounds square roots upwards using integers. It uses π² < 10 and g/2 < 2/5. Across the two layouts and four charge choices the largest rational upper bound is 2432772730703 / 6298560000000. The transfer and second moment arguments are analytic, with the scalar probability implication checked in Lean and the eight rational bounds checked in Python.

The field hypotheses are supplied for this comparison. They have not been measured on the Level 202 slice. Unresolved initial classes, different exposures, other group readers and an all-time binding test remain separate problems.
