# Can the same neutral source be weighed and its energy current measured?

Two matter waves around the same Level 202 ring give identical records to any sequence of freely evolving stock counters. Their measured energies are 16½ and 17½ material units. Their separately read energy currents differ by 35/33. This supplies a signed circulating source for a gravitoelectromagnetic comparison. Three enclosing cuts also test an immediately available candidate for a radial flux. Their electric flux responds to an independently transported unit of charge and stays exactly unchanged under the neutral energy switch. [Measurements and controls](readings.json)

## Prepare the source and hold back three readings

The source occupies a six-owner ring beginning at 1597173359 and continuing to 1597173356. All six internal material contacts act with the native load and exchange gains. All external material terms are excluded during this commissioned preparation. Each owner holds a neutral upper single except for one neutral vacancy coherently spread over the six sites. The enrolled ring, native charges and the two-ended reference hand on the first bond come from the [archived ring](../source_force/README.md) and its [calibrated exposure](../material_equivalence/MATERIAL.md). Both archive cuts have the same enrollment. The winding preparation and phase analyzers use matched replicas. The primary journal did not contain these coherent experiments.

Write the phase increment between neighbouring vacancy amplitudes as k. In the one-vacancy sector the measured squared load difference and odd swap parity give the bond energy hⱼ. Its only nonzero block on sites j and j+1 has diagonals 17/2 and an off-diagonal of −1/2. These are the exact native matrix elements with all electric pointers retained. Summing the six bonds gives H = 17I − (T+T†)/2, where T shifts the tag by one position. The stationary winding modes have E = 17 − cos k relative to the uniform upper-single blank.

One bond’s even/odd phase reading gives the energy and a second bond’s signed exchange gives the probability current j = sin(k)/6. Hold back three more phase readings around a third owner. Two compare adjacent sites. A native neutral swap after the flight brings the two non-adjacent alternatives together for the third comparison. Each analyzer counts both signs and the untouched alternatives. The three withheld readings independently measure the energy current J at that boundary.

| Phase step | Weighed energy | Predicted current from E and j | Held current from three local comparisons |
|---|---:|---:|---:|
| π/3 | 16½ | 2.37998 to 2.38341 | 2.37974 to 2.38317 |
| 2π/3 | 17½ | 2.52406 to 2.52768 | 2.52429 to 2.52772 |
| −π/3 | 16½ | −2.38318 to −2.37977 | −2.38323 to −2.37980 |
| −2π/3 | 17½ | −2.52799 to −2.52436 | −2.52751 to −2.52408 |

Current is in material energy units per native generator-exposure unit. Intervals are outward rounded. All six settings, including the standing controls k=0 and π, have a joint material-count coverage of at least 99.5% under the stated sampling model. Each simulated analyzer has 2²⁹ trials. At the checked mouth-hand exposure near 1/16, ask first whether the vacancy was absent at the mouth and then whether it appears one site clockwise or counterclockwise. These joint counts distinguish the sign of the circulating motion. The hand bounds belong to matched replicas with the same declared exposure.

## Which existing theorem applies?

Partition the ring into three adjacent pairs. Each pair has an internal bond Aⱼ and an outgoing shared bond Bⱼ. Internal bonds have disjoint supports, as do the three shared bonds. Assign each pair its internal energy and half of its incoming and outgoing shared energy. These are precisely the hypotheses of the [finite energy-current result](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2146). For every union of the three pairs, the exact matrix commutator of H with the assigned energy equals the sum of the entering currents minus the leaving currents. The replay checks all eight unions. All three boundaries give the same steady circulation. The matter-energy continuity implication is established on this ring.

Resolving finer bond energies gives J = i[h₀,h₁]. In terms of the imaginary exchange quadrature Yₐᵦ, with mean 2 Im(ψₐ*ψᵦ), the three-site meter is (17Y₀₁+17Y₁₂−Y₀₂)/4. On the winding modes its mean is exactly (17−cos k) sin(k)/6. This proves the E j forecast used above. It differs from counting how often the vacancy passes, even when that count is noiseless.

## What the stock readers cannot decide

Let D alternate +1 and −1 around the even ring. Complex conjugation followed by D maps k to π−k. Since D(H−17I)D = −(H−17I), this transformation takes every freely evolved amplitude to the corresponding evolved partner up to a common phase. Each stock-outcome projector is real and diagonal, and hence commutes with this pairing. Induction along a chosen outcome record preserves its joint probability. Readers may even select later observation times or stock questions from their earlier outcomes. The conclusion applies to stock projections and the same unaltered flight between them. The phase-sensitive energy analyzers break the equivalence.

Thus all such stock records coincide for the modes π/3 and 2π/3 despite their different energies and currents. The same statement holds for the zero-current modes 0 and π with weights 16 and 18. The replay independently enumerates an eight-leaf adaptive control. [Staggered powers, record induction and flux test in Lean](StockTwin.lean)

## Put three flux meters around the weighed source

The two-ended survey starts with the six ring owners, then includes all their enrolled neighbours for two successive layers. It gives sets of 6, 11 and 19 owners with respectively 5, 8 and 11 outward enrolled crossings. These are graph cuts with no supplied proper radii. Every term of either neutral matter wave leaves its electrical pointer unchanged. Consequently the change in electrical Gauss flux across all three cuts is exactly zero at every exposure. A separate compensated positive charge crossing all three boundaries gives −1, −1, −1 in the native outward flux orientation. Stopping it just outside the innermost cut gives −1, 0, 0. Both tests compare the current to a matched blank. [Both-cut acquisition](cuts.json) · [Calculation](measure.py)

A universal static mass flux with positive conversion factor would give a nonzero difference on *each* enclosing cut for source weights 16 and 18, even without resolving the source’s motion. These actual electric readers therefore cannot supply that normalized gravitational flux for the measured ring energy. The units and supports of the *whole* physical source, including the ring’s confinement, still need independent identification. The material-energy continuity theorem does not establish a proper momentum density, an exterior metric response, a measured proper radius, or the ordinary Newton coupling.

**OW-26 remains open.** Under both the [pinned benchmark](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md) and the [upstream version checked here](https://github.com/openwave-labs/openwave/blob/8cae586823180873e1b22099b3c0cb3d71058a59/MODELS.md), a source coupling or an attractive radial force would be substantive gravitational evidence. The positive result here is a matter source and its energy current, independently of that gravitational identification. A source-sensitive exterior metric reader could test the current reversal with the even part of the source held fixed. The present cut-flux control already rejects the electrical substitution on these preparations.

From the repository root:

```sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.mass_current.measure
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m"
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B -m "$m" --archive "$archive"
(cd Lean && lake env lean -j 1 ../model/candidate_laws/reciprocal_seam/openwave/row_26/mass_current/StockTwin.lean)
```
