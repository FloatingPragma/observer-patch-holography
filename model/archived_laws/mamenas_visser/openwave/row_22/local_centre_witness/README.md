# Read the centre phase at the sensing end before reunion

The original transported pair supports a local comparison that distinguishes a supplied phase on the sensing rail from the same phase on the outer routing address. Both local batteries are read on the same starts. A protected reference is essential. A phase common to the two local rails has the routing law. A phase on an untrusted reference, combined with a compensating routing phase, exactly reproduces the material-targeted law. [Protocol](DESIGN.md) · [Observer counts](records.json)

## Interrogate the held end locally

Use the same upper pair from the level-202 sweep-48 archive, its sweep-54 held tapes, and its placements of two and three keyed half-return offers. The original admission record enrolls the moved line and the held home line. Reuse the three outer addresses for zero, one or two repetitions of the posted moved-end hold. At each outer address, split the moved line coherently between a sensing rail and a protected reference rail at the endpoint. Independently replay the same metered turn on the reference rail. The two rails accept the same incoming rung. The home end runs the same booked turn throughout. An early two-port comparison reads the sensing and reference rails before the later three-port round trip is read. Local splitting, reference protection and coherent control are supplied operations. [Original enrolment and ranges](../ranged_extraction/README.md) · [Three-address comparison](../referenced_colour_work/README.md)

Both stations independently clock the two sharp work meters in the common matter-rung unit and calibrate the local transition on each rail against a bypass. The terminal matter rungs and both battery debits are read and retained with the two lamps. Their sum accounts for the change in matter energy on every joined bin. The experiment includes a control that copies the local rail label while keeping those same work readings.

## What the stations record

Let \(X\) and \(Y\) be the signed early lamp means under real and quarter-turn readouts. The stations determine them before using the outer port, or by summing over that port in the full count table. They take separate banks with fixed outer addresses 1 and 2 to read the signed phase. A supplied positive scalar \(\omega^k\) on the sensing rail at outer address \(k\), with \(\omega=e^{2\pi i/3}\), gives \(Y=+\sqrt3/2\) at address 1 and \(Y=-\sqrt3/2\) at address 2. The same scalar on the exterior route gives \(Y=0\) on both. Across the coherent outer addresses, the sensing-rail scalar gives \(X=0\). The exterior routing phase gives \(X=1\). The sampled banks agree with these laws with a simultaneous 99% counting half-width at most 0.002033 per signed read. Copying the local rail label removes the early fringe in every resolved work bin. Recording the independent battery levels and terminal rungs preserves the sensing-versus-route distinction when the rail label remains unread.

The archive with the live sensing arm and the local reference parked gives a resolved ordinary transition overlap. An independent sharp-line measurement forecasts it using only the original input weights and the measured diagonal amplitudes. The table gives the approximate mean of the two station estimates. On the no-added-phase runs with the independently matched protected replay, every \(X\) read gives one and every measured \(|Y|\) is below 0.0011. The reference calibration rectangles allow at most a further 0.0362 change in a signed comparison from rail mismatch.

| Keyed offers | Held sweeps | Native vs parked \(X\) | Native vs parked \(Y\) |
| ---: | ---: | ---: | ---: |
| 2 or 3 | 0 | 1.000 | 0.000 |
| 2 | 128 | 0.321 | 0.070 |
| 2 | 512 | 0.564 | 0.177 |
| 3 | 128 | 0.309 | 0.002 |
| 3 | 512 | 0.362 | −0.019 |

Both stations' counts are independent draws from the finite detector laws on the archived pair. They retain every commissioning stop, both work words, the early lamp and, where applicable, the late port or copied local rail label. [Counts-only replay and calibration bounds](verify.py)

## Finite implication and remaining premise

At each fixed outer address and joined work bin, a scalar on the exterior route multiplies both local amplitudes by the same unit complex number. Their early lamp probabilities therefore agree with the blank. A scalar on the sensing rail changes their relative phase and the signed local read. The two contributors remain coherent because the work words identify the same input and terminal rungs on both rails. Copying the rail label removes their cross term. This closes the detector-level premise for distinguishing a sensing-rail phase from a delayed exterior route phase under the specified protection.

If the local reference also receives the scalar, both amplitudes acquire the same factor and the complete law agrees with routing. Applying the inverse scalar to the protected reference and the positive scalar to the exterior route reproduces the sensing-rail amplitudes at every readout, including the late port and both work words. These controls show why a phase observed with an unverified local reference cannot authenticate a source-specific centre operation. [Finite local probabilities and spoof identity](LocalCentreWitness.lean) · [Archive and detector replay](__main__.py)

**OW-22 remains Partial.** The native held operation agrees with the independently calibrated local transition, and the matched run shows no additional phase confined to the sensing rail. Evidence for a native centre requires an independently authenticated material operation that acts on that rail while the protected reference and outer route stay fixed. The two endpoint debits are complete for the commissioned local holds. Testing a native common load and a physical separation law requires its own work and range measurements.

From the RER root, run the archive replay, counts-only decoder and finite proof.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.local_centre_witness
.venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.local_centre_witness.verify
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_22/local_centre_witness/LocalCentreWitness.lean)
~~~
