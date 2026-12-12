# Can a birth stay on just two faces?

[Three readings by the two holders alone](single/README.md) · Two holders compare three successive electric readings on their shared contact. In all 1,230 simulated windows they recover whether charge crossed at the opening, even without knowing how long they waited. Of the 12 archived zeros, three later oscillate because of nearby transfers. The first five readings predict 660 later values. The same rhythm occurs with and without a transfer. A supplied quantum detector can identify the charge with worst predicted error below 0.51%. The rhythm alone cannot identify a particle clock.

**A single ordinary strict repair can change the electric readings for as long as observers keep comparing, without any of that change leaving two faces.** Of 1,189 certified face pairs on Level 202, 26 have a strict opening on their common boundary. Fourteen recorded a nonzero write. Twelve recorded zero. In a simulation comparing the two possible outcomes, every one of the 26 confines the entire difference. Change a neighbouring opening instead and all 14 such controls send a signal outside by the first comparison.

The repair writes at one contact. No loop is prepared and no frequency filter is applied. On **any three consecutive readings** of a different seam on either face, at least one successive change in the difference exceeds 1/11 in the instrument's units. A static charge alone fails this test. Whether an independently mobile particle can carry this response remains open.

[Selection](DESIGN.md) · [Observations and controls](records.json) · [Opening checks](acquire.py) · [Collider replay](replay.mjs) · [Inference](measure.py) · [Finite identities](Confined.lean) · [Tests](test_confined.py)

## What observers can compare

Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The [register](../../../particles/observer_census/free_field/README.md) fixes the population. We checked both endpoints, original loads, ports, strict flags and opposite electric readings on all 292 listed seams of the 26 patches against the mounted archive. Their areas and incidence come from the pinned [patches](../../../particles/observer_census/free_field/rest_term/README.md). No inference about unregistered pairs follows.

At 1365652459 toward 1365652457 the archived electric change is −3 in thirds of e. The second outcome allowed by [c1](../../../electric.py) gives zero. Compare both outcomes with all other writes held common. Sharp charge readings at the opening distinguish the classes. On copies one can also compare conditional means when other writes are independent. Keep the same calibration, enrolment, flux background and matching of holders' local counts from release under [c2 and c3](../../../SPEC.md#declared-construction). The archive supplies the opening. Subsequent comparisons are simulated. They require continuing records. No elapsed seconds or delivery to observer 0 follow.

The first rim seam of faces 503980 and 503994 changes by +1/3 at count one. The outside pair 1365651592 and 1365652356 sees zero change. Let 1365652374 and 1365652375 change their outcome instead. Now the outside change is +1/57. The smallest of the 14 exterior control signals has magnitude 1/75. Absolute error below 1/300 per raw reading separates those paired contrasts from zero at threshold 1/150. These are required sensitivities. The simulated checks use exact fractions.

## Why every unmeasured exterior change vanishes

Let C be the signed seam by face incidence and A the diagonal areas in hexagon units. Set u to the two corner counts exchanged, with second sign reversed and divided by their gcd, zero elsewhere. Put d = Cu and N = uᵀAu. Every seam touching these faces and both sides of every such seam are known. Direct summation gives

    Cᵀd = 7 Au,       dᵀd = 7N,       N = 2 or 6.

Let J be the change of one sharp write on their common seam j. Its only entry is ±3. Set X = dᵀJ. The two nonzero entries of Au are opposite, with magnitude N/dⱼ. Hence CᵀJ = Au X/N. Consequently

    G = J − d X/(7N),       CᵀG = 0.

Both terms of J have compact support. The identity includes every exterior face adjoining that support, so adding the unknown exterior changes neither equation. On the [area-weighted step](../../../SPEC.md#electric-seams), the magnetic flux difference updates by −CᵀE/3, then E by C A⁻¹ times the new flux divided by three. Substitution gives the **full** differences at any matched count

    E = G + d x/(7N),       Φ = Au y/N,
    (x₀,y₀) = (X,0),        y′ = y − x/3,      x′ = x + 7y′/3.

Common disturbances can be large. The equations are linear. On any exterior completion admitting this step every exterior difference stays exactly zero. The Collider evolves the two launches separately on each finite patch through 16 steps, clamping the missing neighbours for this replay only. The control prediction uses just the first step. The induction supplies the longer guarantee.

The invariant x² + 7y² − 7xy/3 equals X². The oscillating part contributes X²/(36 · 7N) = 1/14 or 3/56 to the conserved form on differences in [these units](../../row_26/catalogue_source/README.md), with κ = 18. The total including G is 1/4. Double these values under the 2ω work convention. Cross terms with the background prevent interpreting either number as the work paid in an absolute run.

## A test on one rim seam

Write a and b for the two successive changes in E on rim seam i over any three consecutive records. Eliminating x and y gives

    81(a²+b²) − 99ab = (dᵢ X/N)² ≤ 261 max(|a|,|b|)².

Here |dᵢ X/N| ≥ 3/2, so at least one change exceeds 1/11. Even error 1/100 on each of four raw readings per change allows a threshold 1/22 against a static difference. Time-varying unmatched backgrounds fall outside this comparison. [Lean](Confined.lean) checks the scalar update, invariant, elimination and bounding identity. The incidence attachment and measurement assumptions are separate checks.

More strongly, a different seam on the support never returns exactly to zero difference at any positive integer count. For rₙ = 9ⁿ xₙ/X the first values are 1 and 2. The recurrence rₙ₊₂ = 11 rₙ₊₁ − 81 rₙ leaves every rₙ nonzero modulo three. Thus xₙ cannot equal X again. Only the three-reading test has a uniform resolution guarantee.

## Separate coherent experiment

On fresh copies use the signed dressed words and two terminal interference settings of the [ordinary birth comparison](../released_memory/ORDINARY.md). Require a common transverse vacuum (c4 and c5), no private sharp copy of the chosen outcome, a fixed common stationary background e, simultaneous openings, matched clocks and the supplied inverse and phase analyzers. The strict amplitudes give equal weights on stay and move after absorbing a known sign. For each setting count blank minus both nonblank outcomes jointly with the other rim charge reports, divided by all trials. The two settings measure real and imaginary parts with the corresponding sign convention. This is a prediction on that apparatus. Archived sharp reports cannot be reused as coherent inputs.

Use [the displacement calculation](../capture/PROOF.md) on a complete spherical extension with no additional harmonic sector. The positive component of J is on a single line d, even in a degenerate frequency space. Put ω = √(7 · 29/36), R = 11/18 − iω/3, g = 1/(36 · 7Nω). A final inverse removes the original electric translation. The squared residual amplitude is |Rⁿ−1|² g X². Every other simultaneous sharp write Jᵦ enters the relative phase through its overlap with G or d. Both vanish off the patch. Write b = dᵀJᵦ and p for the probability of that label. After removing the common calibrated phase −2n Jᵀe/108, the two signed contrasts combine as

    p V exp(iθ),        V = exp[−g X²(1−Re Rⁿ)],
    θ = −n[9−X(X+2b)/(7N)]/108 + g X(X+2b) Im Rⁿ.

No background calibration is needed for the magnitude if the phase is reproducible. The [receipt](records.json) uses lexicographic stay/move words in rim order with equal probabilities, and stores each contrast multiplied by 10¹⁰ and rounded. It also stores the earliest numerical minimum of the pooled magnitude over counts 0 through 256. [Tests](test_confined.py) accumulate the phase by real steps and recompute the vacuum overlap. Per-component errors ε can move the sum of magnitudes by at most 4√2 ε.

Summing the magnitudes gives V ≥ exp(−2g X²) > 0.94161 at every wait. With the sharp retention and an available calibrated correction this implies squared overlap above 0.9708 even with a reference, by the ordinary birth argument. Thirteen cases need no extra report, twelve have one other opening, one has two. For the first example simply pooling the reports gives only 0.00047833 at count 133. A private copy of the target word instead makes every contrast zero, while the sharp comparisons still pass. Neither visibility nor confinement proves independent material translation, an isolated rest mass or a count of exactly one quantum.

## Replay from the research repository

Use Python with the repository dependencies and Node 22 or later. The first command additionally needs the mounted release. The second needs an adjacent Collider checkout. Tests work with the committed receipts alone.

```sh
module=model.candidate_laws.reciprocal_seam.openwave.row_04.confined_birth
python3 -B -m "$module.acquire"
python3 -B -m "$module.measure" --collider
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_04/confined_birth
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_04/confined_birth/Confined.lean)
```
