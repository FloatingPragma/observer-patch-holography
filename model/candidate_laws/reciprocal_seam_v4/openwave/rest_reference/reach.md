# Why a generator for one sweep reaches both ends

**Keep the ordered local visits when writing the source action.** Even if every real influence moves at most one link per count, an exact time-independent generator for the *whole sweep* must compare the two ends of an alternating guide, however long, if its spectrum fits in one turn. The end term can be small. It describes coherent alternatives and does not transmit a message in one count.

[Measurement](reach.json) · [Calculation](reach.py) · [Checks](test_reach.py) · [Recovery from frequencies](cycle.md) · [Ordered contact action](../transfer/calendar.md)

## What can holders 23 and 10 check?

Take the [seven-holder launch](force.md#which-observers-and-which-impulse) with the same charge compensation and clock alignment. Use release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` for the wiring. The comparisons here are simulations. Position 0 is holder 23 and position 6 is holder 10.

Put the lower sharply at 23. On fresh stops ask holder 10 for the lower at 0, 2, 4 and 6 continuing records after release. In the balanced setting the first three probabilities are zero. The fourth is 1/64. All six visits in a row must transfer, each with probability 1/2 along the unique contributing route.

Use the [calibrated sweep angles](cycle.md#recover-the-centered-sweep-without-comparing-different-exteriors) θ and let U = exp(−i K). Interpolate θ on the seven distinct lines by Σ cⱼ exp(−ijθ) for j = 0, ±1, ±2, ±3. This gives K = Σ cⱼ Uʲ. The backward sweep at 23 starts with a wait, so the first three backward sweeps cannot reach holder 10. The only contributing term to K₆₀ is c₃ times (U³)₆₀. Thus the six-count frequency alone, **given the spectrum and branch**, gives the modulus of the end comparison. A common price shifts only the constant when lifted consistently.

Independently prepare the four alternatives (e₀ + z e₆)/√2 for z = 1, −1, i, −i, including their electric writes. Read the mean of K on each from the same spectral calibration. Subtract the second mean from the first and the fourth from the third. These give 2 Re K₀₆ and −2 Im K₀₆. Their combined magnitude must agree with twice the modulus from the transfer.

| Offset | Six-count probability | Magnitude of c₃ | Inferred end term | First difference | Second difference |
|---:|---:|---:|---:|---:|---:|
| 0 | .015625 | .040872 | .005109 | −.006423 | −.007947 |
| ±1 | .015580 | .044349 | .005536 | −.006940 | −.008626 |
| 2 | .015447 | .057185 | .007107 | −.008831 | −.011139 |

A total error of .001 per mean including calibration still resolves each difference. A location mark makes all four initial mixtures identical. The [interval check](test_reach.py) independently encloses the balanced quadratures using the free phases. As a calculation control, set only the end term and its adjoint to zero before exponentiating. The resulting balanced trial predicts a probability .000016505 of reaching 10 after just **two** counts. Exact cancellation of this early signal is part of the registered reading.

## A range theorem on any alternating open path

Use a single mobile label among identical neighbours with the matching electric writes and a fixed exterior. Let the sweep U first visit the even links of a path of n ≥ 2 holders, then the odd links. Allow arbitrary phases on the waiting sites and arbitrary unitary two-site blocks with nonzero transfer. Each sweep repeats. Distance here is path distance between alternatives. Bandwidth D means that matrix entries at distance greater than D vanish.

**Every conserved Hermitian mean of bandwidth D ≤ n−2** has the form

    K = c₀ I + Σ (cⱼ Uʲ + conjugate(cⱼ) U^(−j)),   1 ≤ j ≤ r = floor(D/2),

with real c₀. Conversely every such comparison is conserved with bandwidth at most D.

To prove this, start at e₀ and apply the powers 0, −1, 1, −2, 2, …, stopping at n columns. Their rightmost reachable sites are respectively 0, 1, 2, 3, 4, …, n−1. Each new site has one path using only nonzero transfers and, for negative powers, one initial wait. The columns form a triangular basis. In particular U has simple spectrum, since a vector's powers span at most one direction per eigenvalue.

Conservation for every input means K commutes with U. Expand K e₀ in those columns. Only the first D+1 can contribute by triangularity. The resulting Laurent polynomial in U equals K on the entire basis by commutation. When D = 2r+1 the extra term U^(−r−1) would introduce U^(r+1) in the adjoint. These powers remain independent since D+2 ≤ n. Hermiticity kills the extra coefficient and pairs the others. Conversely a power of order j moves at most 2j places, proving the claim.

**Generating the clock comparison is stronger.** Require exp(−i K) = U in one sweep unit. Let B be the spread of eigenvalues λ of K. They are all distinct. The polynomial above gives a real trigonometric polynomial f of order r with f(λ) = λ on each of the n eigenvalues. Rolle's theorem requires at least n−1 zeros of f′−1 between the extremes. This function integrates to −2π on a period. It is not identically zero and has at most 2r zeros per period by clearing the negative powers. Consequently

    n ≤ 1 + 2 floor(D/2) ceil(B/(2π))     if D ≤ n−2.

For B ≤ 2π this is impossible. Missing the end entry and its adjoint would imply D ≤ n−2. Therefore **every single-branch generator couples the endpoints**, including on a biased guide. Changing the branch separately for different modes cannot keep both bandwidth and total phase spread bounded as paths grow. This is a necessary bound, with no claim that all other branch choices work.

## What follows for the law

A short conserved mean can still exist. For example (U + U†)/2 spans at most two links but does not generate the observed sweep. A broken link invalidates the triangular basis and permits independent prices on the two sides. Both are tested. The original local generators depend on which contacts are active. They reproduce the correct support without an instantaneous time-independent interaction between distant holders.

The proof concerns no additional degrees of freedom, this sharp basis and a single mobile label. On a more general path the [two-layer representation](../transfer/calendar.md) acts on a transformed preparation and detector. One cannot silently carry a distance bound back to the native detector. The signed ten also has a different inventory. No absolute rest price, gravitational stress or all-sector obstruction follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.reach" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_reach"
~~~

Omit `--mounted` for the deposited route.
