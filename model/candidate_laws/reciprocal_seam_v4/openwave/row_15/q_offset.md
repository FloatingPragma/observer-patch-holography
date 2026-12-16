# Can the unseen electric price separate N from P?

**Both complete preparations acquire the same 24μ per comparison.**
Counting only the nine mobile stocks gives 24μ on N and 15μ on P.
The parked lower on P supplies the missing 9μ. The [two flank
readings](../row_13/flank_work.md) still price the specified widening
at +1/3 and −2/3 radians per visit. Neither value sets a rest offset.

[Exhaustive checks](test_q_offset.py) · [Quadratic calibration](../row_26/q_quadratic.md)
· [Separate clock ambiguity](clock_split.md)

## 1 · What cancels

Consider an additional price μ‖DE‖² in phase units, with D the outward
divergence over **all** incident links. On the calibrated sectors DE=q.
In thirds the [seven labels](../../../reciprocal_seam/electric.py) satisfy

    q² = 4 [colour] − 3q,      ‖DE‖² = 4 n_colour − 3 Σ q.

The strict split sends double plus vacancy to upper plus lower in
either order, preserving 9. Quiet repairs, booked swaps, the
[free exchanges](../../SPEC.md#the-local-comparison) and closed face
writes preserve the sum. This holds term by term, hence on every
coherent history in a fixed sector. Equal exposure contributes only
a common phase. Switch differences cancel it too.

The [booked pulses](../../GAUGE.md) preserve the colour block but
can mix upper and lower. A driven weak transition draws charge from
the supplied reference. When ordinary stocks compensate that draw
at fixed total colour count, the identity holds for the combined
system. With an unrestricted external supplier its price needs
independent calibration. A bare weak flip alone fails Gauss balance.
Each of the five [balanced delivery arms](../../CELL.md#source-and-reference)
gives 12 after including its four held stocks.

## 2a · What the observers can check

Use release `20261203-electric-seams-v1` and the simulated follow-ups below.
Compare the holders' continuing records, counting waits on both arms.

* On [Level 202 r3000](../row_26/q_quadratic.md), manifest SHA-256
  `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`,
  all 1,320 tree placements give 12. The endpoint hop and odd sign
  frequencies at one visit cannot see μ.
* On [r7904](../row_13/fragment_work.md), manifest SHA-256
  `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`,
  each of 1,260 ten-stock charge layouts gives 24. Parking at 1557807087
  or moving either flank through vacancies leaves this invariant.
  The 9μ difference on the mobile groups is an allocation. The
  [linear reassignment](clock_split.md) remains independent of μ.

**Unequal closures.** At the [Q handoff](../row_26/q_release.md) after
BC then AB and CD, each word gives 24. Subtracting two copies' electric
records **before squaring** gives 0, 32 or 64 instead. Each changed
lower position exchanges −3 and +1 on a disjoint pair. For independent
draws with probabilities (1−p,p,p,1−p)/2 in AD, AC, BD, BC order,
the mean charge vector is fixed with squared norm 8. Hence the half
mean squared difference is 24−8=16 for every p. Adding μ would shift
the [paired score](../row_26/q_conserved.md) by 16μ without changing
its slope. The score on subtracted records is distinct from a work
reading on a physical transition between the words.

**Where the cancellation fails.** If DE=q+b, an exchange with
δ=qⱼ−qᵢ entering i changes the offset by 2μδ(bᵢ−bⱼ). Adding one unit
on a directed link without changing charge gives defects (+1,−1).
Moving a lower from its tail to a vacancy at its head then changes
the offset by 12μ. This is a non-Gauss control. Omitting a held
exterior can mimic it. To resolve an absolute offset even at fixed
inventory would require e.g. a calibrated coherent bypass of the
entire price, including its idle and supplier phases.

From RER run
`.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_15.test_q_offset`.
