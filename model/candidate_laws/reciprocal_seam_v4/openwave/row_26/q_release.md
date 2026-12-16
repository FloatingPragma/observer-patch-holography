# A distant observer weighs the information in the next two records

**An incoming field energy predicts the first entropy change at Q.** The second answer resolves exactly the missing alternatives, with the opposite entropy slope. Both come from a single charged release. With an explicit clock transfer, the measured propagation coefficients imply the same surface area on all four outcomes. This distinguishes a finite information balance from the geometric balance required by OW-26.

[Release](q_release.py) · [All readings](q_release.json) · [Independent checks](test_q_release.py) · [Entropy identities](SurfaceBalance.lean) · [Geometric implication](q_implication.md) · [Two other receivers](q_overlap.md) · [Exchange work](../row_15/q_work.md) · [Common conserved measurements](q_conserved.md) · [First reports at Q and BK](q_joint.md)

## 2a · One release, with no outcome selected

Use the [Level 202 r3000 chart](surface_metric.md#registration-and-replay), release `20261203-electric-seams-v1`, shot 0, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are fresh simulated follow-ups. Add 1597170000 to the short addresses. A, B, C, D are 7764, 7784, 7736, 7739. A word such as AD puts a lower at A and D and a positive of colour 1 at B and C. G, K, Y, E are 7767, 7787, 7786, 7737, all positive. Hold a neutral upper at 7413 for a clock. Start the other homes vacant.

Prepare cos θ AD + sin θ BC, including the electric readings in each term. Directed BC, AB, CD read (1,−2,2) or (1,2,−2) in thirds. AG, BK, KY, DE read (−1,−2,−1,−1) in both. All other electric and magnetic entries vanish. Each holder can check its Gauss sum. The preparation, relative phase, exterior, sharp stop and matched clocks are supplied. The contact order comes from the registered priorities.

1. Release BC, then AB and CD together for one visit. Count two continuing material records per holder including waits. Keep orders coherent through both visits.
2. Close the stock and flux comparison sharply. Hold the charges and start the free field on the resulting branch. The same two field writes run for every outcome. No choice of signal, circulation or destination depends on the result.
3. Q compares the signed 7412→7456 reading at its first and second continuing field records. These local appointments are counted from the handoff. The registered sharp branch gives deterministic field histories. The calculation uses their Born weights. No simultaneous transverse evolution during the material visits is assumed.

| Lower pair at closure | Q₁ | Q₂ | Energy at the initially quiet face in units of χ |
| --- | ---: | ---: | ---: |
| AD | 0 | 2/81 | 0 |
| AC | 2/9 | 38/81 | 4/81 |
| BD | −2/9 | −36/81 | 4/81 |
| BC | 0 | 0 | 0 |

Absolute error below 1/9 on the first reading and 1/81 on the second suffices for the table. The second limit is set by AD versus BC. This is a design resolution. At fixed preparation the spot checks use exact rational field arithmetic and material probability tolerance 2×10⁻¹⁴.

## Why the energy and entropy agree

BC initially compares identical stocks on either arm. The outer exchanges preserve the squared electric readings. Removing a common phase, each acts as (I+iS)/√2, with S the full electric exchange. Thus for p = (1+sin 2θ)/2 the four probabilities in table order are ((1−p)/2, p/2, p/2, (1−p)/2). The calculation evolves all six possible words. The other two have zero weight. A relative phase i gives p = 1/2 at every θ. The two inputs θ = ±π/12 have identical sharp launch statistics.

The sending face has weight two. Its initial electric curl is −4, 4 or 0. The adjacent six-sided receiver has zero initial field. On the first write the only nonzero receiving entries are the two links it shares with the sending face. Both have magnitude |Q₁|. The integrated magnetic answer there is zero. The [independent current and storage sums](face_balance.md) therefore give the incoming energy

    U = χ Q₁²,        ⟨U⟩ = p U*,        U* = 4χ/81,        χ = 1/108.

The two incoming currents each supply U/2. The unit is the specified action normalization. The total initial electric square is 16 on every branch. The effect is a redistribution. The [work comparison](../row_15/q_work.md) accounts for the switch between matchings.

Let h be the binary entropy in nats. Q can estimate p by counting nonzero arrivals, and independently compare the energy flux through the receiving boundary. At the sharp AD reference θ=0,

    H(Q₁) = h(p)+p ln 2,       H(Q₂ | Q₁) = (1−p) ln 2,
    δH(Q₁) = (ln 2/U*) δ⟨U⟩ = −δH(Q₂ | Q₁).

The first distribution retains the signs. Merging them leaves h(p), whose slope at the reference is zero. The later answer splits the two histories behind Q₁=0. Its conditional entropy is observable without access to the source word. This realizes the finite direct sum with unresolved multiplicities 1, 2, 1 in the [Einstein entropy convention](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean). The common sign record is included once. The [earlier projections](shared_mark.md) give the same algebra with a separate controller.

At θ = ±π/12 the nonzero rates are 3/4 and 1/4. Their first entropies differ by ln(2)/2, their unresolved entropies by −ln(2)/2. The joint entropy is stationary only to first order at the reference. A third setting θ = asin(1/3)/2 gives the uniform first record and tests the [finite ceiling](q_implication.md).

**Controls.** Changing the exchange angle to π/8 on the same alphabet and routing gives p=1/4 at θ=0. Turning exchange off gives zero. Moving the same compensating positive from E to L with DL=−1 instead of DE leaves the material process unchanged. It translates Q₁ by −1/18 and changes the received energies. For a comparison including unequal sign populations this adds a term linear in the signed mean. Retain the reference and both signs when transporting an energy calibration.

## 2a → 2b · A test on the receiving face itself

On fresh copies after the first field write, ask if that same face changes its optical response. Give each of the five distinct neighbouring faces a unit circulation in turn. Subtract an unmarked copy at the next write on a link to a neighbour untouched by the pilot. The [one-write calculation](surface_metric.md) gives the sum of vᵢ for all links to the marked neighbour. The measured responses are 2/9 once and 1/9 four times, identical on all four outcomes. The two links to the same neighbour are unresolved separately by this test.

Use any fixed full-rank two-dimensional assignment of the five neighbour positions, one vector d per neighbour. The affine optical form V = ½ Σ v d dᵀ is unchanged for **every** such assignment. This statement allows no change of placement between arms. Meanwhile the neutral clock at 7413→7458 has zero incident field on both ends. On fresh copies freeze the faces at the first record, release that link alone, and read arrival at 1, 2, 3 or 4 visits. The probabilities are ½, 1, ½, 0 on every branch.

With the [independent clock assumptions](../row_27/matched_rate.md#which-clock-can-see-the-changed-response-at-kb) and a minimally coupled surface scalar, the area per coordinate cell is N²/√det V. The exact probabilities then imply constant area. Even allowing .0005 per closure and clock probability and 10⁻⁶ per signed electric answer gives a ratio below 1.000886 in either order. Each measured pilot coefficient has relative error at most 18×10⁻⁶. All outer products are positive semidefinite, so the same relative bound applies to both eigenvalues relative to the reference form. Multiply the squared clock ratio bound by (1+18×10⁻⁶)/(1−18×10⁻⁶).

The conditional entropy changes at unchanged inferred surface area. The [energy map](q_profile.md), [phase calibration](q_action.md) and [spherical test](q_radius.md) constrain the identification of the bulk region independently of that area inference. Hence this particular area cannot account for that change with a common nonzero conversion. Equating the conditional information to the area of a fixed-volume ball in the shared **three-dimensional** reconstruction requires an independent correspondence to the ball, its reference and its clock. No inference of zero physical gravity follows. There is also no inverse-square strength or lensing prediction yet.

Replay from the repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_release`.
