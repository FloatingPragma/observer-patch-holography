# Can a separate pair detect a quantum light signal on ten faces?

**Scope correction, 14 December 2026.** All tables here use the isolated ten faces. The face on the other side of the source seam was omitted. The [declared chart](seam_extent.md) agrees on the first two sharp readings. On count three the signal pairs read 32e/729 and 7e/162 in charge units, replacing 11e/243 at both. The first cancellation pair responds on count three, the second on count four. Even an early local mean cannot calibrate the vacuum of the larger field. See the [separate route test](route_bound.md) for what follows without the ten-face spectrum.

**In the prepared calculation a receiver can distinguish two coherent routes from every classical mixture of displaced vacua.** The ordinary sharp write alone passes the classical test. The coherent route, calibrated vacuum and comparison of the two routes are additional apparatus. This result does not identify a photon in the archive.

[Plan](PLAN.md) · [Inputs](inputs.json) · [Source and receiver](light.py) · [Probabilities](light.json) · [Independent seam and oscillator tests](test_light.py) · [Inherited field calibration](../../../../reciprocal_seam/openwave/row_04/quantum_flight/PROOF.md)

## Hold the original source fixed first

Use the [two windows and manifest](README.md) with the published ten hexagons of each trial, unit areas and fixed exterior. The table gives holder offsets in the Level 202 archive. Source and receiver compare the same counted interval from launch, including waits, on fresh copies for each stop. These are predicted measurements. The archive supplies the initial changes and contacts. It supplies no absolute vacuum, source herald or delayed arrival.

| Source | Receiver | First response to the sharp write |
|---|---|---|
| 1358954742 → 1358954748 | 1358954730 → 1358954733 | +1/27 in thirds at count 2 |
| 3740017086 → 3740017087 | 3740017061 → 3740017069 | +1/27 in thirds at count 2 |

On the isolated patch the two cancellation examples give zero at their selected receivers for twelve counts, despite exciting the field. Both strict zero controls give zero as well. For an electric impulse on a reference vacuum the field is displaced coherently. Its Poisson mean N is .024510 on the two signals and .027582 on the cancellations. The chance of exactly one quantum on the signal examples is .023916. In any positive mixture of such displacements this probability is at most 1/e, by maximizing N exp(−N). The delayed mean by itself also follows from the classical field step.

## Separate experiment with two routes

On a fresh copy supply the signed source change (+3 on the two signals, −3 on the two cancellations), zero magnetic displacement and the inherited fluctuations about a matched background. Choose boundary data balancing the other stocks. Refer the readings to the freely evolved common background, with a calibrated displacement before counting quanta. These choices matter for absolute counts. Use the original whole exchange primitive in two schedules controlled coherently with equal amplitudes.

* Exchange the two source stocks directly and wait eight counts. The direct exchange cancels the supplied write.
* Take the other five links on the same enrolled hexagon. Exchange in the order 0,1,2,3,4,3,2,1,0 along that path.

Each count includes one free field step after the exchange or wait. The two routes implement the identical transposition even with unique tags for every bystander. The difference of their net writes is a circulation. At the end the stationary gradient difference is zero. Retaining a record of which route occurred destroys the test. Recombine the two controls with a relative phase chosen to cancel the known propagation and background phases. No assumption that v4 autonomously chooses or erases these routes is made.

For oriented seam-by-face incidence C take eigenvalues k and vectors V of CᵀC. Use U = CV and ν² = k(1−k/36) with h = 1/3 and κ = 18. All mode factors act column by column on U or row by row on Uᵀ. From the inherited step,

    f = U √(18/(2ν))
    T = (ν−ik/6) Uᵀ /(k √(36ν))
    d ← (1−k/18−iν/3) (d + Tj).

Start at d = T times the initial change. Here j is the next signed electric write. The independent check evolves the seam and face readings directly. The direct arm ends at zero displacement. Write d for the other output, N = ‖d‖² and r = exp(−N/2). The destructive output D at the source heralds the normalized difference (|0⟩ − |d⟩)/√(2−2r). Its probability is (1−r)/2. The joint probability of D and one quantum anywhere in the ten modes is N exp(−N)/4.

| Source start | P(D) | One given D, all modes | One and D per launch | Lower bound given D |
|---:|---:|---:|---:|---:|
| 1358954742 | .060071 | .824750 | .049544 | .819786 |
| 3740017086 | .070043 | .796656 | .055800 | .789871 |

For the bound use two ideal inclusive detectors after a balanced split of all modes against vacuum. Given D, neither fires with probability (1−r)/2, both fire with the same probability and either specified detector alone fires with probability r/2. For n ≥ 2 quanta the coincidence probability is at least 1/2. Thus one occurs with probability at least 1 − P(neither) − 2P(both). Loss or omitted modes require a separate calibration.

The cancellation routes also produce large conditional probabilities (.863332 and .910591). Those detours pass through a receiver holder, 1358956429 or 3740019169. Only the two signal detours are disjoint from their receivers. No detour is assumed on the zero-write controls.

## What one receiving pair can distinguish

At each of 0 through 12 free counts after routing, take the receiver's oriented electric reading E relative to the reference. Its calibrated vacuum RMS σ is 2.795199 thirds on the two signals. With fᵣ the receiver row of f and dₜ the freely advanced displacement, define x + iy = fᵣ dₜ / σ. Subtract the midpoint using Y = E/σ − x. Compare the readings conditioned on D, its complementary output and an unread route mark.

    C(k) = exp(k²/2) ⟨cos(kY)⟩
    W = (1+C(1))/2 − C(1/2)².

For a mixture of coherent fields each outcome is a random shift plus independent unit Gaussian noise. Undoing this noise makes W the variance of the cosine of half the shift. **W must be nonnegative.** The simulated dark output instead has

    C(k) = [cos(kx) − r cosh(ky)]/(1−r)
    W = −r [cos(x/2) − cosh(y/2)]²/(1−r)².

Replace r by −r for the complementary output. Averaging the raw cosines over both outputs before forming W restores the unread result zero. Each pair must compare its records with the source outcome. Free count 2 below was chosen after inspecting the stops. With exact midpoint and noise calibration, errors ≤ .0001 in each raw dark cosine mean change W by at most .000340. This is a required precision, with no finite-sample detection claimed.

| Receiver start | W given D | W on complementary output | Local one given D | Local interval from three phases |
|---:|---:|---:|---:|---:|
| 1358954730 | −.00068723 | +.00000281 | .108823 | .10878 to .11179 |
| 3740017061 | −.00220415 | +.00001250 | .191457 | .19113 to .20265 |

The last two columns concern **only the normalized receiving mode** b with weights fᵣ/σ. Its conditional single occupation is m exp(−m)/(2−2r), where m = x² + y². The interval is an additional test devised after the cosine comparison. Supply three calibrated phases of that same mode, θ = 0, π/3, 2π/3. Changing the free stop rotates different modes differently and cannot supply this calibration. Average the second and fourth moments of b exp(−iθ) + b† exp(iθ) over the settings. All nonzero harmonics cancel, so

    A₂ = 1 + 2⟨n⟩
    A₄ = 3 + 12⟨n⟩ + 6⟨n(n−1)⟩
    3(A₂−1)/2 − (A₄−3)/6 ≤ P(n=1) ≤ (A₂−1)/2.

The inequalities follow for each integer n from 2n−n² ≤ 1[n=1] ≤ n. The check integrates all three quadrature distributions and independently sums the number probabilities. The two original cosine settings alone give no such count estimate. A quantized oscillator without two photon polarizations can pass these comparisons. Identifying polarization and its transport on the **same** preparation remains open.
