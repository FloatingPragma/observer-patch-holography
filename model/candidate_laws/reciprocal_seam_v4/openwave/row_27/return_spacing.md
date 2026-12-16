# Two launches with the mirror permanently enabled

**Observer 346 recovers a two-count echo twice via face 41, and a four-count echo twice via face 40.** Both mirrors are at 84. Each is tested separately. The second launch follows 4096 continuing records at 346. The mirror receives no trigger or appointments. This removes the timed intervention in the [earlier clock comparison](echo_clocks.md).

[Arm means](return_spacing.json) · [Calculation](return_spacing.py) · [Independent impulse checks](test_return_spacing.py) · [Conditional expansion test](../row_26/echo_scale.md)

## 2a · A continuing field with an independent second sign

Use the [Level 3 pulse apparatus](triangle_echo.md) on release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135. This is a simulated follow-up on the enrolled chart. Hold matter fixed, supply one local record per continuing field step and retain the field between launches. At its count boundaries 0 and 4096, 346 increments the face-127 potential by .1 times independent fair signs a and b respectively. At 84 enable or disable the same supplied canonical shear for the entire run. The shear may do work.

With signed incidence C, face areas A, mirror face j and setting t=0,1 the update of the increments is

    p ← p − Hq,      q ← q + Dp,
    H = CᵀC/3,       D = diag(1/(3A)) + t eⱼ eⱼᵀ / 4.

The maximum absolute row sum of DH is at most 7/3 in these settings. It is similar to the positive semidefinite matrix √D H √D. Each positive eigenvalue λ gives the second-order recurrence with coefficient 2−λ strictly between −2 and 2, hence oscillatory solutions. Zero modes do not grow in flux, and a potential drift in the kernel of C leaves the electric increments unchanged.

On fresh copies stopped at each requested count, 346 reads raw flux p₁₂₇ in the same scaled units. For either launch sign σ score 20 times the mean of σ(2t−1)p₁₂₇ over all eight equally weighted arms. This divides the enabled-minus-disabled difference of sign differences by .2. By linearity the old field drops out of the new sign contrast, including before launch. At count 4096 the **old** contrasts are still .098143 and .210848 respectively. Reusing the first sign would confound the two returns.

| Mirror | First return | Second return | Leading score at each |
|---|---:|---:|---:|
| 41 | 2 | 4098 | 1/36 |
| 40 | 4 | 4100 | 1/729 |

The first outward and reverse taps are each 1/3 at lag one for 41, each 2/27 at lag two for 40. Earlier taps vanish. The first excess at 127 is the product of the two taps and 1/4. Additional shear passes take at least one further count. The replay also checks the two raw sign differences through five counts separately at each mirror setting.

**Timing control.** For 40 only, add −.2b on 128 at the second launch. The [outward cancellation](triangle_echo.md#predict-the-return) delays that leg to count three with coefficient −1/63. The second return now starts at 4101 with −1/3402. A delay can thus arise from an altered launch on unchanged paths. If every raw arm mean has absolute error at most 10⁻⁷, the score error is at most 2×10⁻⁶. A magnitude threshold of .00005 separates all three onsets from the preceding zeros. These are required accuracies on means, without a finite shot guarantee.

## 2b · What the clock comparison permits

The onsets are statistical responses on one local record axis. If launches are exact boundaries and each response resolves the first physical return in its reception bin, the two short elapsed times are in (1,2] and the two long ones in (3,4]. At each launch the long-minus-short difference is then in (1,3), unaffected by an additive turnaround common to the two settings in sender units. This interpretation needs matched launch and reception rates, no extra intermediate binning and a calibrated relation between first response and arrival. A fixed shear supplies neither a comoving trajectory nor proper time per field record. The two faces at 84 have distinct response times even though the observer is shared. Treating them as distinct physical ranges needs an independent placement. The [third receiving face](late_face.md) already challenges a simple angular assignment.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$p.return_spacing"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return_spacing"
~~~
