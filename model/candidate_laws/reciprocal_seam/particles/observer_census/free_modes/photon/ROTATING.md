# Could a turning receiver hide the other polarization?

**Changing the receiver axes cannot by itself explain the count on the Level 202 camera.** A pair of equally transmitted polarizations with arbitrary lossless mixing predicts fewer than **137 coincidences per million** selected trials under the assumptions below. The simulated receiver gives a 99% simultaneous lower bound above **593 per million**. The test uses the [existing count](MATCHED.md) once. It adds no new detector trials.

This conclusion concerns a fixed two-dimensional input and return subspace of the 188 open loops. It allows a different unitary change of basis at every delay. It leaves open unequal transmission, a physical receiver that samples different modes as it moves, and a reconstruction using comparisons outside this opening. It does not exclude light or establish a photon identity. Photon 3/5 and OW-29 Partial remain unchanged.

[Certificate](rotating.py) · [Bounds](rotating.json) · [Independent full-camera check](verify_rotating.py) · [Original simulated counts](matched.json)

## Which comparison would a change of frame preserve?

Observer 1557806150 sends the face 67 packet in the [two-direction experiment](QUANTUM.md). The array staged from face 75 compares its selected output with zero remaining radiation at free comparison 49, then sorts by the sender's dark sign. The vacuum check covers the source region too. It uses the declared quantization, a common parked reference, erasure of the alternative routes and a supplied coherent controller over 100 loops. These are simulated records on a replica. The archive authenticates the geometry and source. The comparisons count each participant's free updates on the declared schedule, with no claim about physical elapsed time.

Consider any two orthonormal one-quantum packets, columns of F. Send combinations of them and compare the two complex return amplitudes against the same pair after t free comparisons. The return matrix is

    B(t) = F† Uᵗ F.

Here U is the [free positive-frequency step](DELAY_PAIR.md). Polarization axes may rotate, swap or acquire phases. Left and right changes of orthonormal basis preserve the two singular values of B(t). If the only difference between the two returns is a lossless change of frame, every unit input has the same total squared return into the pair at that delay. Equivalently B(t)†B(t) is a scalar multiple of the identity. The common return may vary with delay or vanish. The [earlier test](DELAY_PAIR.md) required no mixing. This test allows arbitrary unitary mixing.

This is an operational hypothesis on return amplitudes. It is stronger than requiring two polarizations in free space. Even ordinary boundary scattering can select one direction. The [gauge paper](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L2050-L2065) supplies two polarizations on its specified free action. The [Maxwell composition](../../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean) presumes a physical vector mode. Neither guarantees a polarization-independent return on a bounded aperture. The [pentagon comparison](../../../../openwave/row_27/pentagon_light/README.md) calibrates a turn on a separate sphere. No such angle is transferred here.

## A finite restriction on every possible pair

The camera has 169 distinct free phases, 165 of multiplicity one. For each phase θⱼ let Pⱼ be its spectral projection and Aⱼ = F†PⱼF. The squared return matrix is

    B(t)†B(t) = Σᵢⱼ exp(i t (θᵢ−θⱼ)) Aᵢ Aⱼ.

Every frequency difference between two distinct simple lines occurs just once among all ordered pairs of distinct lines. This is checked against the entire camera, including the 85 loops outside the source component. The proof uses the rational root brackets of the [delay replay](delay_pair.py). For a root k the phase has cosine 1−k/18 and sine √(k(36−k))/18. All positive differences lie below π/2. Order them by sine. The phase derivative is below 1/6 on the brackets, and flooring each radical at scale 10¹⁰ adds less than 1/(18 × 10¹⁰) to the sine error. Allowing 10⁻¹⁰ per difference leaves every required sine separated from its nearest competitor by more than 9 × 10⁻¹⁰.

If the gains agree through delay 14,196 they agree for the corresponding negative delays because B(−t) = B(t)†. Taking the traceless part gives zero at 28,393 consecutive integers. There are at most 2 × 14,196 + 1 distinct exponentials. The Vandermonde matrix on consecutive times is invertible for distinct phase factors, so each grouped traceless coefficient vanishes. This is an exact implication of the hypothesis. We did not measure 14,196 returns or infer exact equality from noisy data.

For each pair of distinct simple lines the isolated coefficient AᵢAⱼ must therefore be scalar. It has rank at most one, so it vanishes. The Aⱼ are positive. Their nonzero ranges for simple lines are mutually orthogonal in a two-dimensional space. **At most two simple lines can contribute.** All repeated lines are allowed in the bound. The argument does not assume a particular second launch, rotation speed or momentum dictionary. It gives no conditioning guarantee for approximate equality at all delays.

## How the count tests the restriction

Use the [matched receiver](MATCHED.md) with its coefficients cᵢ, rim displacements uᵢ, normalization L and one-quantum success vector g = Σ cᵢuᵢ before division by L. Its largest squared projection onto any two simple lines together with all repeated lines is below 0.186. The unrestricted squared norm is below 0.988. The receiver could have seen an unknown incoming packet. No restriction to the predicted spatial shape enters these bounds.

The certificate uses the 103-face component for g because all detector windings are there. Each of its 103 numerical eigenvectors proposes an integer direction v. The exact squared residual of v at its bracket centre divided by the squared separation from the other brackets and by ‖v‖² is below 10⁻¹². Thus after sign alignment the distance to the eigenvector is at most √2 × 10⁻⁶. The assigned brackets are distinct and exhaust the component. With ‖c‖ below four this costs less than 6 × 10⁻⁶ in the projected coefficient. The modal gain in squared amplitude is √(k/(36−k))/6, below 0.1. The listed decimal settings are rounded to a 10⁻¹³ grid only for these dot products. The squared projection allowance of 10⁻¹⁰ covers that rounding.

The sum of absolute controller coefficients lies between 24.7 and 25, so L exceeds 37. Even occupations and three quanta cancel. The five-quantum coefficient is −4. For odd n ≥ 7 the absolute coefficient is at most 2ⁿ/6. Using ‖uᵢ‖² < 0.1 and summing the squared norms across occupations bounds the tail by

    25² [16(0.1)⁵/5! + (0.4)⁷/(36 × 7! × (1−0.4/8))] < 0.001.

Allow arbitrary higher occupations and coherent interference with the one-quantum part. Cauchy–Schwarz on the full allowed subspace bounds the joint probability by (0.186 + 0.001)/37² = 0.0001365961 rounded up. This also holds for a mixture in which each pure input has a different qualifying pair for its one-quantum part. A coherent superposition across *different* pairs need not qualify. The unrestricted ceiling by the same argument is 0.989/37².

The 639,409 coincidences in 1,073,741,824 selected simulated trials give the lower endpoint 0.0005931248 rounded down. In any decomposition into qualifying and unrestricted trials, at least 77.92% of the weight must fall outside the qualifying class. This inference uses the earlier simultaneous sampling interval. It assumes the ideal detector and evolution. The gap in probabilities is not a bound on small polarization-dependent losses.

## Can the test recognize genuine mixing?

On the same camera take the normalized projection of g onto its two strongest simple lines and an orthogonal companion in their span. The two returns mix with amplitude above 0.998 at one delay while both gains remain equal. Their plane is invariant, so this holds for every delay. A single quantum in that projection gives about 122.47 coincidences per million. This mathematical control comes close to the ceiling. It is not a claim that the booked source prepares that pair.

A second synthetic control uses two copies of a two-frequency pattern, one shifted by a common phase per step. The returns mix while their gains agree. Changing just one of the four frequencies gives a gain difference above 0.19. The independent check also finds that the largest possible overlap probability of a qualifying packet with the predicted packet is about 17.95%, compared with the earlier 83.74% lower bound. These checks use the same calibration and do not add independent confidence.

The next physical comparison needs a measured relation between propagation direction, receiver acceptance and the changing observer frames. An explanation with polarization-dependent transmission must predict that difference from the same law and recover two independent transverse responses at a shared signed physical momentum.

## Reproduce

Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. In the [camera environment](QUANTUM.md#joint-simulation-and-verification) run `python3 -B rotating.py` and `python3 -B verify_rotating.py`. The latter uses a separate diagonalization on all 188 faces, evaluates the actual two-line control and checks the lower binomial endpoint. The [original verification](verify_matched.py) checks the controller and vacuum response.
