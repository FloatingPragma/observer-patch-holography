# What can the port tests predict beyond a single contact?

**One more interference comparison suffices on an enrolled tree under the local channel assumptions below.** A receiver can recover a private colour at every chosen stop. Within every complete sweep, some terminal test distinguishes coherent arrival from a position copy by at least .01388 in total variation on the 76-holder example. This second statement is about spatial interference. A persistent private label alone would not imply it.

[Simulated rates](visibility.json) · [Reader](visibility.py) · [Independent checks](test_visibility.py) · [Lean inequalities](Visibility.lean) · [Earlier port tests](../onset/gauge_route.md) · [Separate pair experiment](walls.md)

## Preparation and the missing comparison

Use release `20261203-electric-seams-v1`, Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies contact order and wiring. These are simulated follow-ups to [the cell](../../CELL.md). Hold labels 1,3,4,5 along 0 → 3 → 1 → 18 → 28 with link values 1,2,3,3 in thirds. One mobile colour 2 or 3 starts at 0 among vacancies or in a coherent sum over positions, with the same private spinor over 2 and 3 at every position. The reference stays fixed because the two charges agree. Each position includes the unique −1 writes from 0 down the rooted tree, zero elsewhere. The code checks every outward sum. Only the tree acts. Observers compare aligned continuing counts, including waits. Use fresh copies and one terminal measurement per copy.

Assume the calibrated active map on the two endpoints and their link is the same for all parent-to-child orientations and visits. Give each use a fresh environment, factor simultaneous disjoint uses and assume every spectator and idle link is untouched apart from the specified electric phases. Exclude a controller carrying information about the schedule or other links. On one occupied endpoint, impose the [sharp and phase comparisons and sector assumptions](../onset/gauge_route.md#the-inference-without-assuming-a-reversible-contact) at 0–16, including the stay test. At exact saturation their argument gives the registered gate up to D = diag(1,ω) conjugation, |ω| = 1, with a single environment α independent of label and outcome.

When both endpoints are empty, the active link may still be −1 if the marker is deeper in that subtree. A device that copies only whether the pair is empty passes **all** the occupied tests. To detect it, use the short path 0 → 4 → 7 → 6, with priorities 24,16,17. First visit 4–7. Prepare an equal sum of positions 0,4,6 in colour 2, with their writes. After one count test the same three positions against the normalized vector

    (1, a exp(−iχ), exp(−3iχ)) / √(2+w),
    χ = 1/108,  w = |a|² = .5000037283346774.

Here a is the calibrated 0–16 stay amplitude after stripping the common exterior phase. The extra phases include the idle links. Position 7 and every other miss count. After removing the specified phases, let γ₀ and γ₋ denote projections of the two empty-input outputs onto the correct local words, with norms at most one. The spectator positions distinguish the three contributions. Then with s = 2+w,

    pass = ‖γ₀ + w α + γ₋‖² / (3s) ≤ s/3.

For weights b = (1,w,1) and vectors u = (γ₀,α,γ₋), the deficit times 3s equals

    s Σᵢ bᵢ (1−‖uᵢ‖²) + Σᵢ<ⱼ bᵢ bⱼ ‖uᵢ−uⱼ‖².

The [registered contact](../../SPEC.md#the-local-comparison) attains .8333345761 by its amplitude formula. Copying occupancy gives .5666663187 and additionally distinguishing the two empty fluxes gives .3000000497. Exact saturation forces no leakage and γ₀ = γ₋ = α. With occupied and idle calibrations exact and deficit d, the full corrected output on either empty word is within √(3sd/w) of ideal in vector norm, including leakage. On the marker sector the different empty branches have orthogonal spectator positions. Telescoping h individual visits costs at most h times this error in norm and at most one in probability. Finite accuracy gives no unlimited-time guarantee.

## A comparison in every sweep

At exact saturation the unknown phase is a position convention, multiplying the amplitude at depth ℓ by ω^ℓ. Every term in the [registered motion](../../SPEC.md) acts identically on the private spinor. At a chosen stop a receiver reads position and measures that spinor in the launcher's announced basis, retaining all positions. For example either of two orthogonal X answers is returned with probability one. An unread colour copy reduces this to one half for each. This assumes a common calibrated colour chart.

For a disjoint layer, resolve the contact as well as the output port. On copies stopped immediately before and after that layer, combine the two correct endpoint words with relative settings z = ±1 or ±i. If their amplitudes are x,y, the unconditional port rates are |x+z y|²/2. Record positions outside the layer as well. Put p = |x|²+|y|². Copying the endpoint just before analysis makes both rates p/2. The length of the two half-differences is J = |xy|. It is insensitive to a change of relative phase convention.

Write K for the length after the visit and T for its sharp transfer probability. Then

    J + K ≥ p √(T(1−T)).

For p > 0 the conditional pair is pure. On its Bloch sphere the input and pulled-back output population axes e,f have dot product 1−2T. For the unit preparation r, 2J/p and 2K/p are the sines of its angles to those axes. Decomposing e parallel and perpendicular to r gives |e × f| ≤ |e × r| + |r × f|. The p = 0 case contributes zero. [Visibility.lean](Visibility.lean) checks the local inequality in bisector coordinates and the finite sum under the stated purity, calibration and untouched-holder hypotheses.

Over any window of L layers covering every holder, the sum of the pre-visit p values is at least one. Every holder contributes its initial probability at its first visit. For each phase basis the total variation from the copied control is the sum of absolute half-differences over resolved contacts. The two bases together dominate the sum of the lengths. Thus among the 4L settings (layer, before or after, real or imaginary) at least one has

    TV ≥ √(T(1−T)) / (4L).

This floor loses at most 2ε if each measured distribution has total variation error at most ε. It holds for any pure positional launch with the common spinor. For pure position-dependent colours one may resolve colour first and sum the separate weighted contrasts. The private-answer conclusion then needs a separate common encoding. An inaccessible entangled reference can defeat purity. For example an incoherent uniform mixture of all positions is unchanged by every gate and has zero contrast.

## Measured wiring

Remove the four held sites and enrol a breadth-first tree from 0 with sorted neighbours. The 75 visits form nine layers. The measured sharp transfer at 0–16 gives T = .4999962716653. From a sharp start at 0 the strongest comparison in each nine-layer window is as follows.

| First count | Sum of lengths before and after | Strongest TV |
|---:|---:|---:|
| 0 | 1.242182 | .499991 |
| 1 | 1.367182 | .499991 |
| 19 | 1.335189 | .195873 |
| 37 | 1.535371 | .180282 |
| 256 | 1.523071 | .147560 |
| 1024 | 1.476388 | .137439 |

This supplies a transferable test of coherence. It gives no radius bound. The [booked gauge directions](../../GAUGE.md) alone do not imply the extra comparisons or select this release. The local grade and forecast keep their [earlier scope](SCOPE.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -W error -m "$m.visibility" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_visibility"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_04/Visibility.lean)
~~~
