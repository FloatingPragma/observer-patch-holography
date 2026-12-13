# Can a moving charge screen a broad probe more than a fine one?

**Yes on a prepared three-holder guide.** The holders read 0.599653 of the applied broad signal and 0.947025 of the fine one. A control with identical initial charge frequencies gives exactly one at both scales. Changing only the coherence of the charged preparation changes the result. The experiment distinguishes real polarization of mobile matter from the [extra contact in the distance trial](../consensus/RUNNING.md). It leaves [row 23](../row_23/README.md) open.

[Prediction](screen.py) · [Receipts](screen.json) · [Direct checks](test_screen.py) · [Collider replay](screen.mjs) · [Independent rate calibration](../local_energy/BRANCH.md)

## Two spatial scales, one calendar

Level 1 holders **2, 5 and 21** use 2→5 then 5→21 at priorities 10 and 11. All other contacts and the faces stay fixed. After release each holder counts its own continuing records, waits included. Two counts make one sweep. On fresh copies take one terminal reading after each of sweeps 1 through 128. Average the 128 settings equally without observing the motion in flight.

Prepare two identical colours (label 1) and one lower (label 5). Give the three possible lower positions equal coherent amplitudes, including the corresponding fluxes. The two oriented cut readings in thirds, with rows in order of lower position, are

    Z = [−2 −2]
        [ 2 −2]
        [ 2  2].

Add a fixed profile u = ±h to each row. The equal-power patterns h = (1,1) and (1,−1) have spatial wavenumbers π/3 and 2π/3 per link in the two-link sine basis with zero end samples. This is a ruler defined by the path before any response is read. The profiles differ in the compensating charges they require. They are normalized by their applied field, with no assumption of equal external preparation work.

For u = (a,b) hold outward readings (−1−a, 1+a−b, −1+b) on 2→24, 5→7 and 21→23. All other links leaving this path carry zero. The fixed readings follow by subtracting internal divergence from charge on each of the three alternatives. The exterior graph is connected, so one further colour balances the total and integer exterior demands can be routed along a spanning tree by removing leaves. Hold each exterior fixed throughout its run. No phase is compared between exterior choices.

## A prediction from another contact

Use the [16–12 calibration](../local_energy/BRANCH.md) of g and χ. No reading from this guide sets a parameter. For j = 1,2 let dⱼ be the difference of adjacent unit vectors. The [registered matching](../../SPEC.md#the-local-comparison) reduces on the three possible detector outcomes to

    Hⱼ = χ diag(‖Zᵢ + u‖²) + g dⱼ dⱼᵀ
    T = exp(−i H₂) exp(−i H₁).

The idle cut is included in both visits. All three positions contribute. Each terminal lower distribution p predicts a mean field F = p Z + u, also readable directly at the cuts. The strength relative to the same input with the charge distribution fixed is

    G(h) = h · [F(+h) − F(−h)] / 4.

| Probe | Mean pair F(+h) | Mean pair F(−h) | G over 128 sweeps | Long average |
|---|---|---|---:|---:|
| Broad | (1.239843, −0.040573) | (0.040335, −1.239678) | 0.599653 | 0.603326 |
| Fine | (1.615438, −1.615615) | (−0.278443, 0.278604) | 0.947025 | 0.947239 |

These are calculated predictions on supplied preparations. The direct replay uses the original registered exchanges without refitting either profile. An absolute error below 0.02 thirds in each mean cut reading gives error below 0.02 in G, enough to distinguish the two scales and both departures from unity.

**What causes the reduction?** Mark the initial lower location on a separate unread record before release. The three equal populations now give the identity divided by three, invariant under every sequence of these unitary contacts. Hence G = 1 at every stop and both scales even with motion. With no applied field the coherent launch also returns uniform charge frequencies at every count. A swap-sign check on a fresh initial copy distinguishes them. Its odd probability on either link is zero for the coherent launch and 1/3 for the marked control. Mixing the controls in any proportions scales 1−G by the coherent fraction. The supplied charge sector and preparation therefore matter. A fixed mean charge profile alone would miss the effect.

## Which unperturbed charge line participates?

With u = 0 the uniform mode v₀ and two orthogonal modes v₁,v₂ have sweep multipliers r₀,r₁,r₂. Both relative phases are accessible to holder 2. Supply (v₀ + z vⱼ)/√2 on fresh copies and record lower frequencies p(z) at release and one sweep later. The ratio of

    [p(1) − p(−1) + i(p(−i) − p(i))]/2

between those stops is rⱼ/r₀. The test checks nonzero contrast on each. The principal positive phase differences are **0.848062 and 2.293531 radians per sweep**. They are finite transitions in this charge sector. Their phase branches, support and calendar are explicit.

To separate their contributions, write ρ± for the average over terminal copies with ±h. In the above unperturbed basis expand

    1 − G = Tr[diag(Z h) (ρ− − ρ+) / 4].

| Probe | 0–1 term | 0–2 term | 1–2 term | Diagonal |
|---|---:|---:|---:|---:|
| Broad | 0.400674 | −0.004370 | 0.004042 | 0 |
| Fine | 0.000231 | 0.052708 | 0.000002 | 0.000034 |

The mode split is an inference from the calibrated dynamics. Only the sum needs the two field detectors. The lowest visible transition accounts closely for the broad response and contributes very little to the fine one. A transition frequency alone does not give the spatial onset. Both its overlap and the other transition enter.

## Timing control and limits

For fixed u expand the launch in the three distinct sweep modes with amplitudes cᵢ and multipliers λᵢ. Averaging Tⁿ over terminal **probabilities** removes the cross terms in the limit. The trace norm error of the mean density matrix over any N consecutive sweeps is bounded by

    Σ_{i<j} 4 |cᵢ cⱼ| / (N |λᵢ − λⱼ|).

This follows by summing the geometric series on each ordered pair. Since the largest absolute diagonal entry of diag(Z h) is four, adding the two sign bounds gives a G error at most 0.01014 broad or 0.00105 fine at N = 128. Direct tests also shift the window by 128 sweeps and sample the odd counts instead. The scale contrast survives. No transverse pulse is propagating between cuts in this experiment.

This is a static source with a mobile charged medium and a time-averaged readout. The unperturbed transition is the lowest visible in this prepared guide, with no identification as the lightest charged excitation of the law. The external settings, coherences and finite boundaries remain supplied. No universal change in interaction strength or independently fixed onset follows.

## Replay

Release `20261203-electric-seams-v1`, Level 1 seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The Collider replay uses native enrollment and the charged swaps in WebAssembly `2942b3a5d670dceea255782c1ec41f2b06817da0b794d75f14c83c35918f5916` with the registered two-contact exponential implemented in the replay. The separate continuous pilot is outside this calculation. From RER omit `--mounted` for deposited data.

    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.screen --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_screen.py
    node model/candidate_laws/reciprocal_seam_v4/openwave/calibration/screen.mjs ../large-defect-collider
