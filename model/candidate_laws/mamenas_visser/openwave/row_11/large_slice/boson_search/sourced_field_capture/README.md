# Closed transverse source and passive pickup

A prepared closed current can release energy into the finite face field and a far face can capture part of it. The pickup reads a signed face flux and a positive store gain at the same booking. A single loop and a joined pair give different pickup records, while both reproduce the archived optical probabilities under a phase-only attachment. [Executable](__main__.py) · [Receipt](receipt.json)

## Book the source and receiver

Use the two marked ends of the same active return gateway in the Mamenas–Visser Level-202 10M replay. On each owner's 12-port complex, the source is the first ordered triangular face touching the return port. The alternative source adds the adjacent face across the listed tap seam with orientation chosen to reinforce the current on that seam. Each source is normalized to the same total injected energy. Choose the pickup at the first farthest face from the original source face and use a fixed step-11 booking for both shapes and both owners. The two owners provide separate geometrical enrolments for the same supplied field test. [Archived return and held bookings](../closed_return/README.md) · [Archive byte ranges](../closed_return/archive.json)

| Archived owner and port | Tap seam | Source face | Added face | Pickup face |
| --- | --- | --- | --- | --- |
| 7,961,447 port 10 | (0, 10) | (0, 7, 10) | (0, 10, 11) | (3, 4, 9) |
| 7,961,450 port 8 | (1, 8) | (1, 7, 8) | (1, 8, 9) | (2, 4, 11) |

The field starts in vacuum. At step 1 a supplied source store sends current around its normalized closed path. The pickup has a separately supplied cold store. Each switch acts only on the electric midpoint quadrature of its normalized closed path and its own store amplitude. If the incident amplitude is \(f\) and the store reads \(s\), the outgoing pair is \((s,-f)\). The current impulse is \(f-s\), and the actual midpoint electric amplitude is \(f-(f-s)/2\). The Lean identity gives equality between field work and the opposite of the change in store energy, where each store reports the square of its amplitude divided by two. A cold pickup therefore absorbs \(f^2/2\). The store reads and field work are computed independently. [Finite switch identity](FieldLoad.lean) · [Finite field work theorem](../../../../../../../../Lean/Screen/ScaledMaxwellStability.lean)

## Compare the recorded arrivals

Both enrolments reproduce the following readings in the supplied normalization. The source store debits **0.5** model energy in each illuminated arm. At the pickup booking the staggered field work is negative and equals the opposite of the store gain. The residual field energy plus the pickup gain equals the source debit.

| Source | First resolved signed flux step | Signed loop flux at step 11 | Pickup gain at step 11 |
| --- | ---: | ---: | ---: |
| One face | 6 | −0.007233967 | 0.00025635429 |
| Joined pair | 5 | +0.010258659 | 0.00007479053 |

Reversing the source reverses the signed flux and signed pickup amplitude and preserves the energy gain. The vacuum, parked pickup and early step-2 booking each yield zero pickup gain. The current and electric divergence remain zero everywhere. The supplied step is 1/4 model time units and satisfies the committed carrier's Courant bound. The independently calibrated material comparisons at the two archived endpoints give 0.27915 and 0.27629 radians per reference turn with half-width 0.00714. The relation of those material clocks to field time and store energy remains open. [Sourced Gauss propagation](../../../../../../../../Lean/Screen/SeamChargeContinuity.lean) · [Per-arm readings and clock calibrations](receipt.json)

The native and parked optical replays reproduce 29,760 original sign bits and 2,880 terminal bits. At the enrolled endpoints, attach each prepared pulse to the local material amplitudes as opposite scalar phases on the tap seam. Across the 320 held appointments both source profiles, both orientations and the field-free reference give the same terminal and shared-sign laws to numerical precision. The archive fixes the geometry and the ordinary optical comparisons. A native source, inter-owner field transit, conversion to physical energy, and a photon identity remain open. The new pickup provides a way to distinguish the two field profiles if the native theory supplies the source and receiver coupling. [Finite optical probability identity](../field_phase_ambiguity/OpticalPhase.lean) · [Earlier source-free control](../field_phase_ambiguity/README.md)

Verify from the repository root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.boson_search.sourced_field_capture
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/boson_search/sourced_field_capture/FieldLoad.lean)
```
