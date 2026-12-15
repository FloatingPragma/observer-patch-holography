# What happens if the observers preserve every alternative?

**The full coherent comparison predicts the same spatial metric for all three GH settings.** The position histogram can change its curvature in either direction when the question changes. This difference is measurable on the same releases. It matters for deciding which observer comparison, if any, can serve as a physical ruler.

[Terminal signs](spot_echo.json) · [Calculation](spot_echo.py) · [Four held settings](test_spot_echo.py) · [Position detector](spot_metric.py) · [Independent intrinsic check](test_spot_intrinsic.py)

## 2a · A reference and an independent terminal test

Use the [nine holders](nine_markers.md) from Level 202 `level202-r3000`, release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Keep the [same ABCDF launches](spot_counts.py), tag 4 or 5, initial GH flux zero and all reciprocal writes. Compare each tag separately. The fixed exterior at H,I is 1,7 for the upper or 1,4 for the lower in thirds. Count cuts from 1 through 16, including waits. These are calculated follow-ups. Supply the launch amplitudes, matched stops, phase standards and comparison instruments.

**Launch reference.** In two coherent arms give the marker the normalized amplitudes a(x) and a(y) with the same spectator preparation. Use one binary port. With relative phase 0 or −π/2 its positive probability gives the real or imaginary part of the overlap after doubling and subtracting one. Add the two squares to get K(x,y). Two noncollinear phases suffice and one cannot determine an arbitrary complex overlap's modulus from a single quadrature. Delaying the arm readout through a common unobserved trace-preserving process cannot test the survival of coherence in the released system. The arm probabilities would stay fixed even after erasing the system.

**Terminal test.** Draw one common spectator colour for the pair, and make two conditionally independent trials with the two settings. A joint rotation lets the calculation fix this colour to 3. At cut 16 read the sign of exchanging the entire retained registers of the trials, with no conditioning on results. One positive frequency, doubled and reduced by one, gives the mean sign Q(x,y). The test needs a supplied collective sign measurement including all nine labels and the matching electric writes. The full exchange preserves each copy's boundary condition. Independently exchanging one site's colour or its outgoing flux need not. No such reader is claimed in the archive.

Let s be the [separately measured GH rate after DG](relay_entropy.md) on unmarked calibration trials. At launch the odd probability is p=2s−1/3. Use independent GH lotteries in the two terminal trials, uncorrelated with the marker settings and spectator choice. Redrawing the spectator independently in each trial would multiply both raw means by 1/3. With different spectator colours the six matching backgrounds put the trials in orthogonal inventories. The central normalization cancels this factor. The six symmetric colour directions each have weight (1−p)/6, and the three alternating directions each have p/3. Write r for a direction and wᵣ for its weight. The isometry from the five marker placements and nine colour directions into the launch words includes their electric readings. Thus the amplitude overlap for x,r and y,t is δᵣₜ times the launch overlap. Every pair of matched releases preserves it. The expectation of full exchange on two pure branches is the square modulus of their overlap. Hence

    Q(x,y) = Σᵣ wᵣ² K(x,y) = [(1−p)²/6 + p²/3] K(x,y).

One matched central launch Q(0,0) removes the common factor, with 0 denoting zero offset. The respective mean signs there are 1/8, 1/9 and 1/8. The proof uses unitarity on the retained records, with the same operations for either launch and no discarded information. It holds at every common cut.

## A finite check of the metric

The launch gain N(x) is the pre-normalization squared norm on the calibrated intensity scale. Let x denote offsets in steps of .018. The five unnormalized amplitudes are linear in 1, the three offsets and |x|². After multiplication by N(x)N(y), a fixed two-copy test belongs separately in each argument to the span of

    1, xᵢ, xᵢxⱼ (i≤j), xᵢ |x|², |x|⁴.

The [fourteen settings](spot_counts.py) have evaluation determinant 41472. Thus 105 unordered pairs fix the whole symmetric comparison at each dial. With a fixed apparatus and independent GH lotteries the unnormalized sign is at most quadratic in s. Equality at s=1/4 and 5/12 alone forces zero derivative at 1/3. The middle test checks the absolute normalization and fixes the full quadratic. The four reserved launches agree with interpolation within 10⁻¹¹ in the calculation.

For this pure marker times independent mixed spectator family, K also determines the symmetric logarithmic derivative metric for position. Let P(x) be the unit marker projector. The operator 2∂ᵢP on that factor alone solves the logarithmic derivative equation because P²=P. Conjugation by the common release preserves the equation. Consequently the metric is the Euclidean pullback by √2 P, with Gram kernel 2K. Equivalently gᵢⱼ=2∂ₓᵢ∂ᵧⱼ K at y=x. This inference requires the stated preparation and lossless comparison. A normalized exchange mean on arbitrary mixed outputs does not give this metric in general.

The replay computes tangent and second derivatives of the interpolated Gram representation and contracts the normal components by the Gauss equation. In position units the central metric eigenvalues are approximately .9921, 10.2182 and 133.2890. Scalar curvature is 2.00984 on both tags. **Its derivative with respect to s is exactly zero** wherever the metric is regular, because the entire normalized kernel is independent of s. No simultaneous optimal position estimator is assumed.

## A control that can fail

On each trial record just the terminal marker location and discard its value before exchanging the two remaining registers. This replaces the square of a sum over positions by a sum of squares. At the central launch the raw sign slopes become −.00038119 on the upper and +.00661598 on the lower. The equal-launch sign after this operation is below .023 in every listed case. Absolute errors of .00001 per mean sign would separate even the smaller endpoint difference. These are required resolutions for the control. Numerical replay tolerances give no finite-sample guarantee on differentiated curvature.

**2b · Limit.** On this coherent ruler every fixed-volume area is unchanged at a fixed centre and a fixed physical scale. A varying scale conversion, discarding location information, or a choice of accessible observables can change the inference. The comparison neither selects a physical spatial metric nor establishes a response of a proper area to stress.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.spot_echo"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_spot_echo" "$m.test_spot_intrinsic"
~~~
