# How often did the charged source send one quantum of radiation?

On the centered three-face receiver, **at least 92.2924% of the selected preparations contained exactly one collective radiation quantum**. At most 3.7264% contained two or more. These are simultaneous 99% bounds on a simulated ensemble, conditional on the field and detector calibrations below. A coherent pulse prepared with the same mean occupation in every mode gave a readily distinguishable pair count. The receivers inferred occupation from binary electric-field readings. They made no energy-selective absorption measurement. [Raw clicks, herald totals and intervals](readings.json) · [Replay](measure.py)

| Preparation | Mean total occupation | Mean number of ordered pairs | Lower bound on exactly one |
|---|---:|---:|---:|
| Charge source, odd herald | 0.997450–1.002111 | 0–0.074527 | 0.922924 |
| Coherent pulse of matched modal energies | 0.998270–1.002526 | 0.928127–1.065617 | 0 |
| Source parked, vacuum reference | 0–0.001890 | 0–0.044665 | 0 |
| Same odd herald, half-efficiency reading | 0.498040–0.502228 | 0–0.063408 | 0.434633 |

The table intersects moment intervals with their physical lower bound zero. The previous remote charge interferometer distinguished nonclassical radiation through a displacement fringe. Its 0.99988075 probability of occupying a single quantum came from the calculated odd source shape. The new lower bound uses the counting statistics of a different receiver. Its conversion to occupation applies to every state within the stated detector-tail bound. [Previous witness, number-basis prediction and indistinguishable displaced preparations](../../../observer_tests/photon/charge_loop_quantum/README.md)

## What the instruments supply

The same accepted source supplies the incident radiation for a remote charged-circuit experiment. A second observer measures how a source mark and an intervening coherent exchange rotate its fringe. The occupation bound applies before those interventions. [Two-station transfer and charged-contact scattering](../../row_27/quantum_transfer/README.md)

The Level 202 radius-7,904 archive identifies the enrolled gates of three adjoining hexagons, the sharp birth at 1557806150–1557806151, and the signed field change. The experiment reuses the charged source at observer 1557806886, its two coherent winding routes and its bright/dark comparison. We retain the source's odd outcome alone, before reading the field. The prior protocol supplies the three colour references, a coherent controller, and the centered common displacement reference. The c4 bracket and action unit set the quantum scale, and the c5 ground sets the vacuum reference. The archive supplies no photon counts. [Source and authenticated wiring](../../../observer_tests/photon/charge_loop_quantum/README.md) · [Field, clock and quantization premises](../../../SPEC.md#declared-construction)

At an appointment counted from the end of the source route, both endpoints report each enrolled seam electric reading in the shared orientation. Observer 1557806150 combines them over the three hexagons. This is an ideal, commissioned joint electric quadrature reading. The electric components commute on c4. The receiver uses only those components on a single replica, including for correlations between modes. Distinct appointments and meter settings use independent preparations. The source's mean displacement and each arm's fixed longitudinal reference are calibrated. For the signed seam-by-face incidence matrix C and K = CᵀC, mode j has unit eigenvector vⱼ and eigenvalue kⱼ. Its dimensionless position reading is

$$X_j=\sqrt{\nu_j/\kappa}\ v_j^T K^{-1}C^T E,\qquad
\nu_j=\sqrt{k_j-h^2 k_j^2/4}.$$

The posted matrix product annihilates longitudinal gradients. The receiver scale gives the c5 vacuum variance 1/2. Every aperture endpoint uses its continuing comparison counter at the declared c3 rate. The effective clock progresses only through these appointments.

## From electric clicks to a number interval

On each replica the receiver randomly chooses an integer appointment between 0 and 62 with probabilities fixed solely from the aperture geometry. For a mode of free angle ωⱼ per comparison, Xⱼ rotates into its conjugate quadrature. The square, fourth power and products of two squares contain a constant term and finitely many harmonics. The clock weights cancel every nonconstant harmonic exactly. For each unwanted frequency θ choose an integer m with cos(mθ) negative. The three appointments 0, m and 2m have relative probabilities 1, −2cos(mθ) and 1. Their characteristic function vanishes at θ. Summing twelve independent such waits cancels the frequencies 2ωⱼ, 4ωⱼ and 2(ωᵢ ± ωⱼ) in the corresponding products.

With an overbar for that clock average, the c4 oscillator algebra gives

$$
\overline{X_j^2}=N_j+\tfrac12,\quad
\tfrac23 \overline{X_j^4}=N_j^2+N_j+\tfrac12,\quad
\overline{X_i^2X_j^2}=(N_i+\tfrac12)(N_j+\tfrac12) \quad(i\ne j).
$$

Nine binary meters cover the three squares, three fourth powers and three cross products. Each meter clips the electric amplitude at ±10 and compares its nonnegative score with a uniformly randomized reference between zero and full scale. The sign-insensitive electronics accepts multiple large-amplitude outcomes. A click thus estimates the specified moment, with full-scale values 100 or 10,000. The simulation evaluates the joint probability of the randomized appointment and threshold before drawing the pooled binary count. It computes clipped moments by Gaussian integration by parts and checks them against numerical integration. Each odd-arm bank starts with 2³⁶ simulated incident copies, about 1.79 billion of which get the prescribed source herald. Control banks take 2³¹ copies. All nine meters are included on all four arms.

The clipping calibration requires E[exp(Xⱼ²/4)] ≤ 64 for each mode at each appointment. No occupation cutoff is imposed. For the declared odd source, its quadrature density is bounded by 2/(1−exp(−2‖d‖²)) times the incoherent mixture of the two route Gaussians. Integrating their exponential moments verifies 64, including the added vacuum noise in the loss control. For a different source the tail bound needs its own certificate. A single fourth-power meter misses at most 64 × 10⁴ × exp(−25) of its true mean. A cross product misses at most twice that, by bounding it with the fourth power of whichever clipped magnitude is larger. These bounds enter all intervals. Two-sided exact binomial intervals share a 1% error budget across 36 banks. They cover simulated shot noise. Calibrations of field gain, centering, clock and vacuum are treated as supplied exact settings.

Let N sum all three occupations. Each integer n obeys 1[n=1] ≥ n − n(n−1) and 1[n≥2] ≤ n(n−1)/2. Taking expectations transfers the measured first two factorial moments directly to the one- and multi-quantum bounds. The independent audit formed three oscillator quadrature matrices on an 8³ tensor basis and projected their completed products onto every state of total occupation at most three. The averaged identities, including off-diagonal elements, agreed within 8.0 × 10⁻¹⁵. Inverting the raw counts separately via the F distribution gave the one-quantum lower bound 0.92292435. The integer inequalities hold at arbitrary occupation. [Pointwise proof](OccupationBounds.lean)

## What can imitate the reading?

Any positive mixture of coherent pulses, under the same calibrated quadrature response, has conditional Poisson occupation and obeys E[N(N−1)] ≥ E[N]². The measured mean exceeds 0.99745 while the pair bound is 0.074527. The coherent control also resolves the expected order-one pair signal. Unconstrained classical noise or electronics programmed to emit these bits can duplicate finite records. This comparison uses the c4/c5 calibration and the independently specified clipped electric meters.

The half-efficiency comparison mixes each measured quadrature with independent vacuum noise at equal powers. This realizes the electric readings of a calibrated attenuation channel. Full-efficiency records predict a held mean of 0.498725–0.501056; the held reading gives 0.498040–0.502228. This control supplies the loss channel. One-quantum occupation of this finite aperture is stronger evidence for a photon candidate. Species identification still requires, among other evidence, massless propagation and a calibrated two-helicity field in an effective three-dimensional domain. These readings establish neither an archive count of spontaneously radiated photons nor an individual absorption event. OW-29 retains its existing local grade.

From RER run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_29.occupation_counters.measure`. From its Lean directory run `lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_29/occupation_counters/OccupationBounds.lean`. Release `20261203-electric-seams-v1`, Level 202 radius-7,904 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, three-face wiring SHA-256 `9ad23f0c879985a8aa91f055557dd4c89b409ddb6d7d7e64e92da3f6095367d0`.
