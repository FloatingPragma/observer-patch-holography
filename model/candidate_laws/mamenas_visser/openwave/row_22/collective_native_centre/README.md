# Read a collective circular code on the held pair

The archived marked turn has a genuine circular line close to a 120-degree phase, but the two original held ends do not give the same phase on a collective code. At three keyed offers and 128 sweeps, the two logical branches give 2.075914 and 2.200349 radians. The target is 2.094395. A real rotation tuned to 120 degrees on both calibrated planes gives the exact cubic phase on the coherent code. Its comparison law changes when the local work registers start at sharp energy. [Protocol](DESIGN.md) · [Full counts](records.json)

## Calibrate both logical limbs

Use the level-202 sweep-48 transported pair and the actual posted rotations at the moved and home ends, starting from sweep 54. Both endpoints have a fixed axis and two opposite circular lines. Calibrate the positive angle at each end on independent starts. Align the two original coherent preparation limbs with a supplied local conversion. One limb carries a positive circular line at the moved end and the fixed line at home. The other carries the fixed line at the moved end and the positive circular line at home. The code spans both limbs and includes their coherent superposition. Conjugating the preparation uses the negative circular lines. The parked trials use the 128-sweep calibration axes. [Pair enrolment and keyed placement](../ranged_extraction/README.md) · [Posted marked and clear blocks](../protected_native_centre/README.md)

The fixed axes contribute unit phase, so the two logical limbs read the two circular eigenvalues. A collective scalar has to act equally on both limbs. To check that implication directly, the stations compare each limb and the coherent pair against the two primitive cube roots. The stations read the sensing and independently replayed protected rail against the same parked bypass on separate starts, and then compare the sensing and protected rails. The angle clocks, pair conversions, coherent rails and root references are supplied metrology. The rotated words in the native arm are the posted ones from the archive.

## Read the closest held panel

The closest live comparison on the tested waits is three keyed offers at 128 sweeps. Both stations resolve the 0.124435-radian split independently of the root-referenced pair readings. Each native endpoint angle excludes the target within its separate calibration interval. The table gives the fraction of dark readings against the positive cubic reference, averaged across the two stations. The counts are independent draws from the detector laws under the archived preparations.

| Held word and preparation | Dark fraction |
| --- | ---: |
| Native, circular line at the moved end | 0.000084 |
| Native, circular line at home | 0.002788 |
| Native, both limbs of the coherent code | 0.001445 |
| Native, original pair without the circular conversion | 0.56453 |
| Clear-sector words on the same marked calibration axes | 0.44506 |
| Copied moved angle on the home plane, both limbs | 0.000086 |
| Tuned real 120-degree rotation on both planes, both limbs | 0 |

The simultaneous 99% interval enclosing the two native full-code dark estimates is [0.001363, 0.001531]. The real tuned control gives zero dark clicks against the calibrated orientation and about three quarters against its conjugate. The corresponding negative circular code reverses these results. The copied-angle arm yields a common phase on both limbs, but that common phase still differs from the cubic target. The supplied clear-sector orbit runs the same archived schedules on the same code coordinates and has a different phase law. This difference and the phase of a tuned probe cannot by themselves identify a native source charge. [Counts-only calibration and detector analysis](verify.py)

## Keep the work reads on the same starts

On the separate sharp-meter bench, prepare the circular code first and then commission two sharp local batteries for the held drive. Each lamp record retains both local debits and both terminal matter rungs. Each debit fixes the corresponding initial rung and balances the matter change. The supplied encoding occurs before these held meters and has its own preparation boundary.

An idle reference carries zero debit. In the matched joined records, only the corresponding work components can interfere against it. A coherent phase measured before introducing the sharp batteries therefore need not carry over to this read. At the three-offer 128-sweep panel the sharp native sensing-versus-idle overlap is about \(-0.0015+0.021i\). The real tuned 120-degree word gives about \(-0.0010+0.0263i\) on the same sharp instrument. Both differ from the primitive scalar overlap \(-0.5+0.8660i\). The exact scalar installed after the lifted drive instead gives the cubic overlap against the equally driven protected rail and preserves the entire matter and debit histogram. A route phase common to all three paths leaves the records unchanged. A third bypass distinguishes one spoiled reference from the installed scalar. Coordinated spoilage of both references reproduces all three pairwise records.

The finite test checks each logical branch separately. Products of endpoint line phases imply the collective eigenvalues, and distinct branch eigenvalues exclude a common action. The root-referenced dark law sums the squared residuals on the two orthogonal limbs with their preparation weights. This establishes the scoped obstruction even though the moved line comes close to 120 degrees. The real tuned positive control establishes that a real physical rotation can give a nontrivial complex scalar on a suitably chosen collective code. [Finite code and dark-port identities](CollectiveScalar.lean) · [Archive and detector replay](__main__.py)

**OW-22 remains Partial.** The posted held words provide distinct calibrated native circular phases, and the supplied collective control gives the exact scalar on its coherent code. The native scalar premise for the metered transported source remains open. Its next test needs a source-linked collective action with the same cubic phase on both limbs and compatible work registers, independently protected references, and a separately calibrated native shared load and physical range.

From the RER root, run the replay, the independent records decoder and the finite identities.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.collective_native_centre
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.collective_native_centre.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/collective_native_centre/CollectiveScalar.lean)
~~~
