# Can a proper-volume correction use the charge at each end?

**One change of the mobile P preparation keeps the mean charge at both ends fixed. The two entropy changes still disagree with every common assignment of area scores to the four local labels.** An independent volume response could restore stationarity at this reference. It would have to obey a quantitative comparison across the two ends and two preparations.

[Four readings per label](end_volume.json) · [Calculation](end_volume.py) · [Checks](test_end_volume.py) · [Colour sectors](colour_edge.md) · [Fixed-volume survey](ball_survey.md)

## 2a · Which perturbations do both ends see?

Use [the same two mobile lines on N and P](../row_14/mobile_charge.md), on the closed ten-holder Level 202 guide of radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Keep the parked companion, exterior and electric writes. At the matched stop before A, observers 1557806147 and 1557806862 (sites 0 and 9) report vacancy, upper U, lower L or colour C. Retain all trials. Use each line and equal sums with relative phases 1 and i on fresh copies, with the [calibrated phases](../row_13/free_pair_gap.py). Repeated preparation and phase control are supplied.

Write L,C also for the last two probabilities. The [symmetric neutral order](../row_13/band_cost.md) gives U = r times the vacancy probability, with r=1 on N and 2 on P. This holds for the whole input span. Each of the three colours has frequency C/3 by the singlet condition. Distinct local labels have orthogonal remaining inventories. Thus the full one-site entropy is the entropy of these six answers. For Z,X,Y the ordinary two-line Bloch coordinates, let M be the 2×3 response of (L,C). Subtract the equally mixed reference from the readings on line one and the two equal sums to obtain its columns. The mixed reference and the least singular values are

| End | L | C | Small singular value |
|---|---:|---:|---:|
| N0 and N9 | .101075 | .754268 | .01170 |
| P0 | .009251 | .859446 | .00387 |
| P9 | .151915 | .697003 | .04776 |

At each end both local frequencies can vary independently around the reference. The allowed variations include coherences at this stop. The reference is steady at sweep boundaries. We do not require the changes to be steady.

Put h=(1−L−C)/(1+r). The full entropy gradient in (L,C), in nats, is

    g = (ln(h/L), ln(3h/C)) + r ln(r)/(1+r) (1,1).

This gradient determines L,C uniquely by the two ratios and normalization. On P, the extreme lower frequencies over **all** two-line inputs are the mean plus or minus the norm of the first row of M. They are .005365 to .013138 at 0 and .050067 to .253764 at 9. Thus the gradients cannot agree even at a different full-rank P reference. This rules out cancelling both derivatives by **one common linear score** for the local labels. It includes any area and volume scores combined with the same fixed multiplier at both ends.

## Holding two local charges fixed together

In thirds the charge mean is C−3L. Cross the two three-component responses (−3,1)M and normalize. This gives a direction w ≈ (.812012,.486797,−.321970) in Z,X,Y order. Prepare Bloch vectors t w for |t|≤1, using the exact calibrated cross product. This is one common change for both ends. The mean charges are constant along the entire path. The lower frequency derivatives are .003148 and .014082, and the colour derivatives are three times these. Direct differentiation at zero gives

    (dS/dt)/(dL/dt) = g · (1,3) = −2.23384 at P0 and −3.84261 at P9.

Any common label score contributes the same normalized derivative at both ends. Any differentiable function of each local **mean** charge contributes zero, even with different gains. A clock counting a fixed number of appointments also contributes zero. Recording the full charge distribution retains two frequencies and escapes the one-mean test.

For a finite check suppose each probability used to construct M and the reference is accurate to ε=.00002, including numerical and preparation error. This is an allowance, not sampled precision. The operator error of M is at most 2√6 ε. Each lower extreme moves by at most (1+2√3)ε. From the reference rates each component of g moves by at most 130ε, bounding the log derivatives over these intervals. Thus even if an estimated w misses exact cancellation, the **largest** residual on a unit Bloch variation at either end exceeds .0017 nats for any common area score and mean-charge correction. Indeed if both residual norms are ≤b, the unresolved local gradient lengths are ≤b/σᵢ, with σᵢ the lower singular bounds. Their difference projected on (1,3) must cover at least 1.6087−8·130ε. This requires √10 b(1/σ₀+1/σ₉) at least that large. This stability statement assumes exact neutral symmetry and the calibrated two-line domain.

## 2b · What an independent geometric survey would have to return

Test a common linear area meter a and a separate common linear volume meter v, each allowing arbitrary scores for vacancy,U,L,C. Absorb a common positive entropy conversion in these scores. For either meter w the observable gradient is

    wᵣ = (w_L,w_C) − (w_vac + r w_U)/(1+r) (1,1).

Allow a separate fixed-volume multiplier λ per end and preparation. Stationarity on all the tested changes would require

    g = λ vᵣ − aᵣ.

For a round flat reference λ would be 2/R if the material entropy already uses the corrected region and the two scores have the appropriate area and volume units. A separate material boundary response proportional to volume would change the effective multiplier.

On P the difference g₀−g₉ = (2.65824,−.34982) forces v₂ parallel to this vector. This excludes charge, squared charge, occupancy and a constant clock separately. Moreover Γ = g_L−g_C = ln(C/(3L)) removes the neutral weights altogether. On either inventory Γ is the **same affine function of λ** with nonzero slope. The measured values at N0, N9, P0, P9 are .91128, .91128, 3.43291, .42485. Thus a held survey must give

    λ_N0 = λ_N9,      (λ_N0−λ_P9)/(λ_P0−λ_P9) ≈ .161706.

Use the rates in the receipt for the numerical test. The equal N rates use the reflected N lines. At the preceding error allowance each Γ moves by under .0023 since ε/(L−ε)+ε/(C−ε) bounds its change. The normalized multiplier at either N end must then lie within .002 of .161706, before any survey errors. This constraint applies at the stated mixed references. It allows the volume to change and does not presume identical end geometries.

The condition is also sufficient for fitting these slopes within the stated score class. Normalize λ_P0, λ_P9 to 2,1 by an affine change absorbed in the meters. Choose v₂=v₁=g_P0−g_P9, with both neutral scores zero. Then a₂=v₂−g_P9 and a₁=λ_N0 v₁−g_N0 differ only by a common shift. If a₂−a₁=(k,k), assign a the scores 4k on the vacancy, −2k on U and the two components of a₂ on L and C. This control fits by construction. The readings have yet to identify a geometric meter independently.

**Held change of reference.** A universal pair of meters would also have to work on a stationary 3:1 mixture of the same two lines, first line heavier. Its P gradient difference becomes (2.42242,−.22463). The determinant with the first difference is .25030. Even allowing the multipliers to change, these two differences cannot both be parallel to one volume direction. This last exclusion requires transfer to a second reference. It does not rule out a construction valid only at one vacuum, a nonlinear area response, a nonlocal volume reading, or a different material entropy.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.end_volume"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_end_volume"
~~~
