# A common held echo phase with four sharp work records

Two complementary copies of the archived pair give an exact common forward-versus-adjoint phase when all four work meters return to ready. The same zero-debit word supports both logical limbs. At the closest recorded stop, three keyed offers and 196 sweeps, observers measure about \(-2.0917\) radians, 0.002710 radians from the negative cubic root. Both stations resolve the difference with a separately calibrated root reference. Copying the four midpoint work values at this placement cuts the late visibility from about one to 0.0515. [Protocol](DESIGN.md) · [Complete work and lamp counts](records.json.gz)

## Prepare two copies and retain the degenerate work word

Use the level-202 sweep-48 transported pair and reuse its posted moved- and home-end holds from sweep 54. Fill two local memories independently using the established original enrollment, and join the filled slots in order. Compare the two incoming rungs at each endpoint to total one. This supplied comparison retains the two alternatives in which opposite copies carry the original rung pair. It preserves their coherence and succeeds with probability one half on the joined enrollment. Record both original commissioning denominators, surplus filled slots and failed total-rung checks. [Original pair and held bookings](../ranged_extraction/README.md)

In each code limb, the moved endpoint holds one rung zero and one rung one. The home endpoint holds the same total with the copies interchanged. One sharp battery per copy and endpoint records the terminal change. The lamps are recorded jointly with all four terminal matter rungs and all four work words. The receipt stores each full word by its terminal rungs and logical bin. The battery identity fixes its initial rung, so each stored bin decodes to one complete matter-and-debit word. In the midpoint-copy control the same identity reconstructs every intermediate debit as well. All final failures remain in the bank.

On each copy the active rail replays the actual posted turn. A separate protected rail independently replays that forward word, and a supplied adjoint reference undoes the turns in reverse order. Compare both forward rails with that reference. A separate order control swaps the two halves of the posted word without inverting their turns. The clear-sector control replays the same postings on the supplied clear comparison. An installed cubic phase on the matched adjoint serves as a positive control with the same prepared source and sharp meters. [Earlier collective comparison](../collective_native_centre/README.md)

## Read the observer records

Before drawing any new lamps, use all 512 archived stops at each placement. Keep stops with computed all-zero-final-debit probability of at least one percent and select the closest chord to either primitive cubic root. This retrospective scan selects 432 sweeps from 90 qualifying stops at two offers and 196 sweeps from 46 at three offers. The two fresh detector banks at each selected stop are seeded samples of the finite laws under the archived preparations.

| Keyed offers | Wait in sweeps | Final all-zero work probability | Measured common phase across stations, radians | Visibility with midpoint copied | Visibility with half-order altered |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 432 | 0.02528 | +2.041329 to +2.041634 | 0.553 | 0.092 |
| 3 | 196 | 0.04128 | −2.091923 to −2.091515 | 0.0515 | 0.574 |

The simultaneous 99% count intervals covering both three-offer bank phase estimates lie within [−2.093173, −2.090265], separated from the independently measured negative root interval in each station. The direct negative-root comparison gives 40 dark clicks among 20,972,319 all-zero reads and 43 among 20,970,087. The matched installed-root banks give zero dark clicks. Both original logical limbs agree with the exact common-phase reading at both placements. The clear comparison gives phases near +2.883 and −2.756 radians on the respective selected panels. [Independent count, calibration and meter decoder](verify.py)

## What makes the scalar work-compatible

A zero debit fixes a diagonal amplitude on each copy. Write \(U\) and \(V\) for the actual moved- and home-end words. One logical limb contributes \((U_{00}V_{11})(U_{11}V_{00})\). The other swaps the factors and contributes the same \(A\). The adjoint reference contributes \(\overline A\). Both rails therefore have the same probability of the selected complete word, and the logical phase is exactly \(A/\overline A\) wherever \(A\ne0\). This closes the finite common-phase premise relative to the adjoint on this supplied code and recorded cohort. The selected native phases differ from the primitive cubic targets.

For the midpoint control, let \(a_w\) be the forward amplitude through intermediate work word \(w\) into the final ready bin. The reverse path contributes its conjugate on the same word. Leaving the midpoint unread sums amplitudes before the comparison. Copying it gives separate records, so the conditional complex contrast becomes \(\sum_w a_w^2/\sum_w |a_w|^2\). The resulting contrast agrees with the counted losses. The near-unit terminal-only result therefore depends on which earlier work the observers record. [Finite product, debit and adjoint implications](WorkCompatibleCentre.lean) · [Two-copy replay and exact selection](__main__.py)

**OW-22 remains Partial.** Native posted rotations give a work-compatible common phase in the commissioned two-copy echo on the complete zero-debit cohort. An exact cubic native action with independently protected references remains open. The experiment also leaves the source of any native common load and the calibration to physical separation to separate measurements.

From the RER root, run the archive replay, independent decoder and finite identities.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.work_compatible_centre
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.work_compatible_centre.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/work_compatible_centre/WorkCompatibleCentre.lean)
~~~
