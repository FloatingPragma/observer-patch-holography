# Match the neutral bridge phase before testing a common centre

**OW-22 remains Partial.** At three keyed offers the all-plus bridge return has a resolved negative phase relative to the source-matched neutral reference on the first held limb. The second limb agrees with zero within the counting bound for every source preparation. The retained records exclude a shared phase on those two returns and exclude both primitive cubic phases on either limb. [Complete counts](records.json.gz) · [Design](DESIGN.md)

## Match the source and the sharp work readings

Use the archived sweep-48 pair at the 128-sweep stop and the same posted turns at sweeps 183–185. Keep the two independently emitted neutral inputs and their delivery tags. In separate starts send upper and conjugate lines, reverse the orientation assignments, or send the axial pair. Retain the four held work readings, both independent bridge batteries, all three spectral outputs and each sign word. The compared all-plus bin requires that the marker and both neutral stocks return to their input addresses and rungs, with all six work readings at ready. The receipt preserves preparation refusals and every terminal outcome. [Metered bridge and clock definitions](../bridge_material_holonomy/README.md)

Only three exchange histories return the marker to its first address. On each, an independent sharp preparation measures the probability that its marked rung returns. Separate neutral-only starts read the joint return's complex quadratures against a unit reference. The matched arm uses the same transported neutral preparations and posted rotations with the positive square root of the calibrated marker return probability as a real attenuation on each returned path. The auxiliary path register retains attenuation failures and nonreturns in orthogonal labels. Reading the path bits in the sign basis gives the same parity weights as the three signed contacts. This comparison matches the accepted work and source cohort. Its complete distribution of terminal work can differ from the marked arm's distribution.

The archived rotations define the supplied attenuators before sampling. Independent calibration counts constrain each gain and neutral overlap. The separate parked-arm read reproduces their combined neutral reference within its own count and calibration bounds. A supplied cyclic address shift on this neutral arm gives a dark positive-root lamp on both limbs and preserves its entire terminal work marginal for all signed words. [Archive replay](__main__.py) · [Counts-only decoder](verify.py)

## Read the remaining phase

On the three-offer bridge the source-matched neutral phase reverses sign when the circular preparations switch addresses. The computed all-plus residual phases on the first limb are −0.266416 radians in the upper configuration, −0.266667 with conjugated orientations and −0.206003 with axial inputs. The corresponding count envelopes across both stations, including path calibration, are [−0.314, −0.231], [−0.302, −0.221] and [−0.245, −0.156] radians. On the second limb every interval includes zero. Their combined envelope is [−0.057, +0.052] radians. The two-offer bridge resolves a smaller negative axial residual on the first limb at both stations. Its circular limb intervals overlap at this count budget. Each bank uses seeded draws of the finite detector law on the replayed settings.

In each returned history, the measured neutral overlap weights the difference between the marked complex return and its real attenuation. A common phase on the two limbs would give an exactly real cross product between their residual comparison amplitudes. The disjoint three-offer intervals rule that out, and both phases lie strictly between the two primitive cubic targets. The sign of the first-limb residual persists under the reversal of the neutral preparation. These records attribute the residual to the marked part of this metered path comparison. They leave the physical static work law open. [Finite path and common-phase implications](MatchedBridgePhase.lean) · [Official confinement criterion](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L126)

The next comparison can independently match the complex marker phases of the three histories, then test a time-reversed or reordered marked loop on both limbs. Keep the zero-work return and measure the same source-blind route control to determine whether ordinary path phase cancellation leaves a common signed cubic.

From the RER root, run the archive replay, independent decoder and finite proof.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.matched_bridge_phase_residual
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.matched_bridge_phase_residual.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/matched_bridge_phase_residual/MatchedBridgePhase.lean)
~~~
