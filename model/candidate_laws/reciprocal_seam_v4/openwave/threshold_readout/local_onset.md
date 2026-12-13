# Which first charge oscillation survives a change of detector?

**Adding the signed signals first gives a spurious onset at π/2 on both guides.** The separate local comparisons detect .722734 on six holders and .368100 on twelve for the same matched preparation. A second preparation predicts those frequencies from its own measured lines without using the guide length.

[One-sweep readings](local_onset.json) · [Decoder](local_onset.py) · [Independent checks](test_local_onset.py) · [Two sources with equal charge profiles](onset_scale.md) · [OW-23](../row_23/README.md)

## What the holders do

Use the [same Level 1 guide](extent.md#a-common-preparation) on the first six or all twelve holders from 4 to 10, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies wiring. The following measurements are simulated on prepared copies. One sweep spans three continuing counts on each participant's clock, aligned at release. Keep the exterior fixed and the internal electric readings at ±2 throughout, with their signs following the lower's position as prescribed by the exchange.

Use both [stationary launches](onset_scale.md#why-the-two-uniform-charge-readings-are-possible), uniform v and matched w. Either gives probability 1/N of the lower at every holder at every unperturbed stop. In fresh trials holder j multiplies the alternative with the lower there by −i or +i at release. Coherent preparation and these calibrated local phases are supplied. After one sweep each holder i reports the frequency of seeing the lower. Call the resulting two tables P₋ and P₊, with inputs in columns. Also obtain Q by starting the lower sharply at j. The sharp table is common to both launches. All measurements are terminal.

Write F for a sweep, x for either launch, Fx = λx and D for the diagonal of √N x. Define Z = D†FD/λ. This matrix is accessible without a parked phase reference. A local phase z changes the normalized output amplitude at i to 1 + (z−1) Zᵢⱼ relative to its unperturbed value. Since Qᵢⱼ = |Zᵢⱼ|², expanding both squares gives entrywise

    Re Z = ½ + Q − N(P₋ + P₊)/4,
    Im Z = N(P₋ − P₊)/4.

The identical formula with Zᵗ gives the response after t sweeps. **Held check.** For an input at holder 4, the predicted signed probability difference at that same holder after seven sweeps is −.03125 for v and −.15625 for w on the short guide. On twelve holders both give −.05208333. Every output agrees with a separate seventh-sweep release within 10⁻¹². Dephasing all initial locations gives P₋ = P₊ everywhere and fails the unitary consistency check.

## Avoiding a blind detector

For a positive angle ω let Π₊ and Π₋ project onto the multipliers exp(−iω) and exp(+iω) of Z. A missing line has zero projector. The contribution to N(P₋−P₊)/4 at sweep t is the entrywise imaginary part of

    exp(−itω) R(ω),    R(ω) = Π₊ − conjugate(Π₋).

Thus a frequency different from 0 and π is accessible in the full signed comparison exactly when R is nonzero. Sum the squared magnitudes of its entries **before** combining probes. This squared Frobenius norm is invariant under orthonormal changes of input and output basis. A nonzero value means some tested pair responds. Individual probes can be blind.

| Holders | Launch | First visible ω | Sum of squares | Signed trace of R | R at 4→4 |
|---:|---|---:|---:|---:|---:|
| 6 | v | .252680 | 1 | 1 | +.295766 |
| 12 | v | .067037 | 1 | 1 | +.161259 |
| 6 | w | .722734 | 1.523810 | 0 | −.125988 |
| 12 | w | .368100 | 1.503920 | 0 | −.031026 |

On w the frequencies above and below the reference pair exactly, except for the uniform line. Hence summing only the same-holder signed differences gives (4/N) sin(πt/2). That sum loses every lower resonance. The full comparison shows why the same apparent threshold at two lengths is insufficient evidence for an intrinsic scale.

## Why one endpoint suffices here

For the balanced path, the [free dispersion](../consensus/RECOIL.md#why-the-frequencies-have-this-form) gives the angle θ(k) = 2g − 2 asin(sin g cos k) at k = rπ/N, r = 0,…,N−1. The [local sign calibration](onset_scale.md#a-sign-calibration-of-wave-number) fixes this standing-wave label. Put h = √(1−sin²g cos²k) and C = cos g cos k/h. For r > 0 the first-site probability of this mode is

    p₀(k) = (1+C)/N.

Indeed the pre-visit amplitude differences have magnitudes proportional to sin(jk) for link j in path order. Their squared sum equals twice the measured sum B = 1−C of odd probabilities. Thus the first squared difference is 4B sin²k/N. Only the first link changes the endpoint in a sweep after removing the common price. Its transfer amplitude has magnitude sin g. Dividing the squared endpoint change by 4 sin²(θ/2) gives the formula, using sin(θ/2) = sin g h B. For r = 0 the probability is 1/N.

For v every positive line has nonzero endpoint weight. For w, pair k < π/2 with π−k. Their endpoint weights differ by 2C/N, strictly positive. Thus even on this launch the endpoint kick and charge detector see every paired line.

With the [independently calibrated](origin.md) g = π/4 the first angles a for v and b for w obey

    a = π/2 − 2 asin(cos(π/N)/√2),
    b = 2 asin(sin(π/N)/√2),
    cos b = 1 − sin a.

The final equation predicts the matched line from the uniform one after eliminating N. Both predictions agree with the one-sweep charge reconstruction to 10⁻¹². As N increases these first frequencies scale as π²/N² and √2 π/N respectively, per sweep on this guide family.

## Resolution and scope

For absolute probability errors at most ε = 10⁻⁶, the reconstructed matrix error in operator norm is at most η = 12√(7²+6²) ε by the entry bounds. The exact reference matrices are unitary with minimum eigenvalue separation above .067 in chord distance. Each perturbed eigenvalue stays in its own radius-η disk by the normal resolvent bound and continuity. Its angle error is below .000111 radians. Integrating the difference of resolvents around a circle of radius .067/2 gives a projector error at most 2η/(.067−2η). Adding both projector errors gives less than .00664 on the paired endpoint coefficient. This assumes known pairing, exact launches and kicks, and the stated probability precision. The decoder checks unitarity and exact pairings on ideal model probabilities. Finite data alone would not prove an exact coincidence.

This identifies a first observable frequency for each preparation across the complete local charge comparison. The measured frequencies track the supplied mobile length and the chosen stationary branch. The kick changes no electric price coefficient. Identifying a lightest physical charged source, matching its scale to a change of interaction strength and predicting that change across probes remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.local_onset"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_local_onset"
~~~
