# Can one unchanged mean rule out a hop?

**Yes under an exact condition on every input.** Consider one lower charge and two vacancies at 10, 11 and 13. At a matched count, holders 6 and 20 compare the signed electric records they get with motion allowed against the records with the charge held. Under the [one-receiver theorem](REMOTE.md), equality of those means for every preparation forces all three position probabilities to stay fixed. The same argument works at each of 78 remote seams on this chart. Agreement on a few test preparations has a much weaker meaning.

[Exact survey](meter.py) · [Receipt](meter.json) · [Grounded Laplacian and controls](test_meter.py) · [Earlier test with several receivers](REACH.md)

## Which comparison?

Use the [three-address construction](../joint_field/ACTION.md#reduction-using-the-three-addresses) on the Level 1 chart, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Keep the compensating charges at 36, 39 and 74 and fix the exterior. Each receiver counts one continuing record from the aligned release on fresh copies, with the inherited free step as reference. Agreement concerns the **mean signed difference** over copies. The chart is deposited. The arbitrary preparations, calibrated detectors and alignment are assumptions of this theoretical test. These comparisons are separate from registered tree evolution.

Write A = 10–11 and B = 10–13. The two moves from 10 write +3 on A or B respectively. Let D give the outward sum at each holder. In the fixed exterior sector all circulations have zero outward sum. With C any 26 independent oriented face columns put

    L = I − C(CᵀC)⁻¹Cᵀ,       E = y + 3 e_A P₁₁ + 3 e_B P₁₃.

The code checks DC = 0 and rank D = 79 on 105 seams. Thus L projects onto the longitudinal directions, and DL = D. In particular Ly is fixed. Only the static term

    (LE)ᵣ = (Ly)ᵣ + 3 Lᵣₐ P₁₁ + 3 Lᵣᵦ P₁₃

can depend on the address after projection. Pⱼ is the projector for finding the lower at j. This decomposition is a derivation. The actual receiver gets the whole signed reading including its transverse part.

Suppose the active unitary U preserves χQ(E,Φ) plus a fixed Hermitian matrix on the three translated words on the domain of the [theorem](REMOTE.md). For a nonbridge receiver r outside A and B, equality with the free electric mean on every input entails exactly free transverse evolution there. The free step preserves LE. Subtracting the transverse equality leaves U†(LE)ᵣU = (LE)ᵣ. If its three offsets differ pairwise, each Pⱼ is a quadratic polynomial of (LE)ᵣ by interpolation. Hence U†PⱼU = Pⱼ for all three j. The operation can still change phases. Conversely a change of any position probability requires some input with a changed mean at that receiver under these hypotheses. Different receivers can need different inputs.

## Receiver survey

Use the chart orientation from the lower to the higher address. The table omits the common offset at 10. The last two columns give entries of the free matrix K. A sharp write of +3 on a contact outside r, followed by one free step, changes the mean at r by −3 times the corresponding entry.

| Receiver | Offset at 11 | Offset at 13 | K at A | K at B |
|---|---:|---:|---:|---:|
| 6–20 | −.141599 | .051621 | 0 | 0 |
| 0–3 | −.147802 | .100358 | 2/87 | −2/87 |
| 33–35 | .106972 | −.106870 | 0 | 0 |
| 38–77 | .043261 | .077496 | 0 | 0 |
| 0–16 | 0 | 0 | 0 | 0 |

All 99 nonbridge seams outside the two contacts have three distinct offsets. Among them 78 have both K entries zero and neither endpoint at 10, 11 or 13. This is the [remote criterion](REACH.md#assumptions) applied to both contacts. Holder 0 on 0–3 lies outside that subset. The four bridges 0–16, 12–16, 17–19 and 45–65 give three equal offsets. In the simpler single-contact calculation, every one of the 10,100 ordered pairs of distinct nonbridges has a nonzero longitudinal cross term. These counts use exact fractions. A separate test obtains L by solving the graph Laplacian with the potential at 0 fixed.

**Cancellation matters.** An immediate local write has zero total effect off its own seam. The transverse change cancels the entire remote longitudinal change there. At 6–20 cancellation still holds after one free step, whereas at 0–3 the difference is already nonzero. Treating the static term by itself as a signal would violate this control. The theorem needs the stated energy hypothesis and exact agreement over the input domain.

## What two receivers can bound on sharp launches

The following bound needs a separate estimate of the transverse contribution. For a sharp launch at i let p be the probability of leaving i. If the offset of i is an extreme of the three values, all departures change the mean static term in the same direction. The magnitude is at least p times the nearest offset gap. If i is in the middle, a complete departure can instead give zero. For instance at 33–35 the [recorded mixture](meter.json) of 11 and 13 exactly mimics 10 in the static mean.

Of the 78 remote seams, 17 put 10 at an extreme. After surveying the chart, choose 38–77 for a launch at 10 and 33–35 for a launch at either tip. These choices give gaps above .04326, .10697 and .10687 respectively. If the total mean differs from the held comparison by at most ε and the transverse part by at most η, including errors, then

    p ≤ min(1, (ε + η)/.04326).

The two rows also have independent columns for the two tips. One can reconstruct changes of their mean probabilities if both static differences are available. A bound on η needs its own evidence, for example a calibrated comparison of the signed differences across the chart weighted by I−L. A bound on each input mean then contributes its absolute weight times its error. The exact theorem gives no such bound from approximate agreement at just one receiver.

## Replay

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.meter"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_meter"
~~~

Add `--mounted` to the first command for the mounted release check.
