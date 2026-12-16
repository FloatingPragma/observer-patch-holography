# Paired field readings predict the Q entropy change

**Two independent runs of the same preparation suffice.** On all nine tested backgrounds the incoming energy of the field difference predicts the first entropy slope at Q in every probability direction about the equal-word reference. A finite inequality holds for every distribution of the four words. The energy used here is a comparison between records. Its physical coupling to geometry remains open.

[Measured pairs](q_variance.json) · [Calculation](q_variance.py) · [Controls](test_q_variance.py) · [Finite inequality in Lean](QVariance.lean) · [Comparison across receivers](q_aperture.md) · [Two later measurements](q_conserved.md)

## 2a · Keep the background fixed within each pair

Use the simulated [two-contact release](q_release.md) at Level 202 r3000, shot 0, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. For each [choice of background](q_weights.md) repeat the same experiment independently. Keep every sharp word, including repeats. Match each holder's first continuing field record after handoff. Varying all the word frequencies requires the supplied preparations in that test. The original two-arm release alone varies just one direction.

* Q reads 1597177412→1597177456. The three electric answers are a setting-dependent offset plus 2X/9, where the letter X is 0,+1,−1,0 on AD,AC,BD,BC. Each setting has the same spacing. To assign letters, resolve the offset and the reading with combined error below 1/9.
* The team on **1597177412→1597177415** compares the first electric increments and the two incident magnetic reports between independent copies. Subtract each field reading before evaluating the [inward current](face_balance.md). Double that single port's current to obtain the receiving face total UΔ. This prediction never uses the Q electric answer. The two ports share a face and a holder.

The linear field step takes the difference of the two inputs to the difference of the outputs. The common background cancels. Before the first write the difference vanishes on the receiver. Its magnetic difference stays zero. The only two entering links carry equal absolute electric differences. Each supplies half the stored difference energy. The sender's magnetic difference divided by three times its face weight gives the same prediction after squaring and multiplying by χ. Direct replay on all six unordered distinct pairs in every setting gives

    UΔ = U★ (X−X′)²,      U★ = 4χ/81 = 1/2187.

The prime denotes the other run. Repeated words have zero difference. The two opposite outer letters give 4U★. A central and an outer letter give U★. Measured energy here uses the [centred action convention](q_action.md).

## A bound without fitting a response to any launch

Let x, y, z be the probabilities of the positive, central and negative answers, p=x+z and b=x−z. Independence gives

    V = ⟨UΔ⟩/(2U★) = xy + yz + 4xz = p − b².

For the reference (¼,½,¼), V₀=½ and H₀=3 ln 2 / 2. In nats, writing D for relative entropy to that reference,

    H − H₀ = ln 2 (V − V₀) + ln 2 b² − D,
    H − ln 2 V ≤ ln 2 − (1 − ln 2) b².

To see the second inequality, take the three reference probabilities times exp(2bX−b²). Their sum is exp(−b²) cosh² b ≤ 1. The entropy inequality against these weights gives D ≥ b², including when one or more letters are absent. Equality in the maximum H − ln 2 V = ln 2 requires b=0 and D=0, hence the reference trit distribution. How the central letter splits between AD and BC remains free.

[Lean](QVariance.lean) proves the paired formula, its quadratic dependence along every tangent and the bound. [The signed first law](SurfaceBalance.lean) gives δH = ln 2 δV at the reference, including independent changes of the two sign populations. A held symmetric p=⅔ trial gives V=⅔ and H=ln 3. Taking p=⅔ with only positive outer letters instead gives V=2/9 and H=h(⅔). A single deterministic sign and a single deterministic central letter both give zero variance even though their absolute received energies on the blank background differ. The variance predicts the derivative and bounds the finite entropy. It does not generally determine the histogram.

For a bounded readout, 0 ≤ UΔ/(2U★) ≤ 2. With n independent pairs the standard error of its sample mean is at most 1/√n. This excludes calibration errors. Reusing records in many overlapping pairs does not give that many independent trials.

## 2b · What survives a change of reference?

The [equal-total controls](q_mixed.md) exclude a common linear score of raw face energies even with an extra term from the log generator. Paired differences use the ensemble mean implicitly. They cancel a constant displacement without learning it from a second apparatus. Pairing DE with DL on AD instead produces a spurious electric difference of 1/18. Pairing each shot with itself makes every difference zero. Both controls invalidate the paired interpretation.

On the symmetric p family all four electric histories are linear in the two outer signs with zero mean signs for every p. The mean field is therefore constant. Half the expected energy of independent differences on each face equals the mean energy minus the energy of the mean field, by the quadratic identity. Its derivative equals the [original signed redistribution](q_profile.md). The [spherical range bound](q_radius.md) still applies to that proposed stress.

The inequality maximizes a function of observed probabilities. An identification of −ln 2 V plus a constant with a physical area contribution would need its own fixed-volume survey and independent calibration. This finite measurement does not supply either premise.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_variance` from the repository root. From `Lean/` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/QVariance.lean`.
