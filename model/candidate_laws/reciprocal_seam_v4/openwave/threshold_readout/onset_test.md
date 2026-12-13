# Could a change at one distance hide in the transfer bins?

**Ten sharp starts and one count recover every successive distance price on the twelve-holder pair.** All ten increments agree with 1/36 radian per count. A control raises the increment from eight to nine links by 25%. Every isolated hop on the first matching misses it. Two simultaneous hops expose it and predict the changed momentum readings.

[Terminal rates](onset_test.json) · [Calculation](onset_test.py) · [Checks](test_onset_test.py) · [Original pair](pair_vertex.md) · [Order return](pair_vertex_return.md)

## What the observers compare

Keep the [two charges, writes, waits and exterior](pair_vertex.md#what-the-observers-compare). These are simulated follow-ups on Level 1 wiring from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Number the holders 14, 32, 35, 34, 73, 53, 55, 54, 57, 77, 79, 76 from zero. At the first common count 35–34, 55–54 and 79–76 act. Prepare one colour and one lower at the following positions, in that order.

| Starts | Possible separations after one count |
|---|---|
| (1,y), (0,y) for y = 2, 6, 10 | From y−1 to y, or y to y+1 |
| (3,6), (2,7) | 3, 4, 5 |
| (3,10), (2,11) | 7, 8, 9 |

On one set of copies compare both terminal addresses. Record the probabilities p₁, p₂ of a separation change of magnitude one and two. On separate copies record the odd frequency o per moving bond, using the calibrated exchange sign including the write. All attempts count. No distant phase comparison enters this reconstruction. A retained address record before the sign check would give o = 1/2 and erase the inferred gradients.

Allow **any** real diagonal price V(d) depending only on separation d, with the same positive g multiplying each active I−S. The price includes any unknown common offset. Write xⱼ = [V(j+1)−V(j)]/g. The visit generator has the same mean at the start and end of that count. Each of m initially movable bonds starts with exchange cost g and ends with mean 2go. Consequently the mean distance cost change in units of g is m−2Σo.

* At a single outward hop starting at d, this gives p₁ x_d = 1−2o.
* For the remaining intervals [d,d+2], start at d and at d+2. Each end can move only towards the other possible separations. The two equations are

      (p₁+p₂)x_d + p₂ x_{d+1} = 2−2Σo
      −p₂' x_d − (p₁'+p₂') x_{d+1} = 2−2Σo'.

The first six equations cover increments 1, 2, 5, 6, 9, 10. The two blocks cover 3, 4 and 7, 8. Positive single-hop probabilities give strict row dominance after permutation. Hence two price profiles giving the same records have identical increments in units of g. This proof allows coherent simultaneous transfers and needs no assumption that the two marks move independently. It uses one mean conservation equation per start, so ten starts are sufficient and necessary **for this linear inversion of ten unknowns**.

## Calibrate the exchange and test the missing distance

Use the separate [adjacent swap](pair_vertex.md#a-forecast-from-three-local-frequencies) s = sin²g = 1/2. The first single-hop trial gives x₁ = 1/(9π) in exact model arithmetic. Put ρ = √(1+x₁²/4). Its measured hop probability p obeys pρ² = sin²(ρg) by the [local rotation](../../SPEC.md#the-local-comparison). Even allowing long visits, the exact rates force g = π/4. Indeed g must be an odd positive multiple of π/4. Equality of the second sine squares makes ρ times that odd integer plus or minus ρ a multiple of four. This requires the integer to be one since ρ is irrational by [transcendence of π](branches.md).

At total error ε ≤ 10⁻⁵ per frequency take the supplied broad bound 0 < g ≤ 4000. The swap puts g within 1.1ε of an odd multiple G of π/4. The first two readings give .000155 < ρ−1 < .000158 and .5 < pρ² < .50014. If G ≥ 3π/4 then .00035 < ρg−G < π/4, so |sin²(ρg)−.5| > .00034. Only the first branch survives. Arbitrarily high turns at finite precision remain outside this test.

Add 1/144 radian at d > 8 inside the exponential as a **control**. On every first-count orbit with at most one moving bond this adds a scalar or zero. Sharp launches there cannot see the change. On (2,11) the two local odd probabilities each rise from .50884135 to .51049881. The inversion finds 5/144 on 8→9 and 1/36 elsewhere. The planted distance rule is a sensitivity test and assumes no local mechanism.

Use the reconstructed V and g for the [separate zero-pitch launch and opposite transfers](pair_vertex.md#what-the-observers-compare), retaining misses. The receipt uses the full charged evolution. Reconstructing the generator from the sharp-start data predicts each bin within 2 × 10⁻¹⁰ in numerical replay.

| Transfer per cell | Registered | Changed |
|---|---:|---:|
| π/3 | .00355022 | .00353446 |
| 2π/3 | .00182272 | .00185240 |
| π | .01887444 | .01887655 |

For either table the inverse maximum-row-sum norm is below 2.001 by diagonal dominance. Matrix and right-side errors are bounded in the corresponding norms by 3ε and 4ε. With max |x| < .045 on the receipt, each x costs at most 2.001(4+.135)ε/(1−6.003ε) < 8.28ε. Each gradient in radians costs < 6.57ε. At ε = 10⁻⁵ this resolves the local change. For the smaller transfer contrasts take ε = 10⁻⁹. Remove the common V(1), sum at most ten gradient errors and allow 6 times the g error for three exchanges. The unitary integral bound and twice the amplitude error plus readout give < 146ε per bin. These are conditional error budgets. Divide receipt integers by 10¹⁰. Local rows list p₁, then p₂ if applicable, then the odd frequencies in priority order.

**Scope.** This is a complete distance test in the specified generator family on a finite guide. The price independent of d cancels. Position-dependent prices, modified exchange matrices, retardation and interactions outside the supplied pair sector need separate comparisons. No intrinsic variation appears here and the lightest charged excitation setting a physical onset remains unidentified.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.onset_test"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_onset_test"
~~~
