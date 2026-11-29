# The raw sphere clock survives delivery to an empty neighbour

Two simulated observers delivered **67,095,022 unfiltered clock-bearing returns in 134,217,728 launches**. The previously vacant receiving port carried the original material with fidelity above 0.99999675. Comparing terminal clock phases after the same word recovered all four source frequencies. Reading both ends of every trial accounted for one occupied register before and after a successful delivery. **OW-03 remains Partial.** The experiment establishes clock transport while leaving the work to create the clock from an empty material stock undetermined. [Protocol](PROTOCOL.md) · [Counts and refusals](results.json) · [Original rest-clock measurement](../weighed_return/README.md)

## The same hand at a second address

Each donor is the complete unfiltered level-13, cell-0 return left by the archived pair of formation sweeps. The receiving stock is the actual unfiltered return at the lowest-numbered adjacent port with a sector-0 record. “Empty” here means that observers find zero of the marked material units at that address. In the original formation, a measured fair sector choice follows an already prepared superposition of both sectors. Its initial preparation carries the material reference. [Sphere preparation and archive](../../../../../experiments/mamenas_visser_formation/README.md#initial-preparation-and-bookings) · [Original sector selection and optical weighing](../weighed_return/DESIGN.md)

The ordinary fresh-stock comparison rotates both addressed registers and left the previously empty port unoccupied on every launch. When observers retained the two actual outputs of the SWAP-sign comparison, either sign delivered the full internal polarization to the receiver with conditional probability one half. This specializes the already tested transport mechanism to the four clock sources. The separate four-hop experiment used an arbitrary qutrit entangled with a private reference. Its vector identity also applies to these raw clock preparations. A changed service that explicitly exchanged the two endpoints delivered the source on every launch. [Four-hop reference transport and finite implication](../../stock_transport/README.md) · [Exact two-endpoint comparison](instrument.py)

| Source to receiving port | Clock arrivals at A / B, each from 16,777,216 starts | Hand advance at the destination, combined interval in rad/radar round trip |
| --- | ---: | ---: |
| 1 to 0 | 8,388,408 / 8,389,339 | [0.76108, 0.77699] |
| 2 to 3 | 8,386,208 / 8,385,957 | [0.44867, 0.46555] |
| 4 to 3 | 8,386,035 / 8,385,473 | [0.31310, 0.32806] |
| 10 to 0 | 8,386,893 / 8,386,709 | [0.46121, 0.48821] |

For each successful arrival, the receiver compared its polarization to a fresh reference taken through the same known contact rotation. Two additional cohorts used the frame compensating that rotation and read the axial-to-circular hand at launch and after one optical round trip of the original word. All eight measured advance intervals contain their independently measured home intervals. The arriving hand has visibility above 0.40145 at every stop. Dephasing the received material in its three modal labels preserves its arrival and modal probabilities and puts every hand visibility below 0.00319. The timing protocol uses the original word on the arrived stock. An autonomously chosen different word at the destination may drive a different clock. [Quadratures and complete denominators](results.json) · [Detector construction](instrument.py)

## Where the energy goes

For each retained comparison, the sign projector is a linear combination of identity and endpoint exchange. Both preserve the sum of the two sector-one indicators. The subsequent local Kraus branches preserve each observed sector. Products, mixtures and adaptive histories of these operations conserve the total across every involved register. The two labs tested the originally empty/empty, occupied/empty and occupied/occupied configurations under all three services. Every trial preserved its original total. Across the 72 sign-and-endpoint banks the joint 99% upper bound per setting for a change in that count is $8.12\times10^{-7}$. As soon as both endpoints are counted, the inter-sector energy shift $H\mapsto H+\delta N$ adds the same energy before and after every such transition. Its work cancels exactly, even if an independent nonmaterial pointer measures the balance. [Finite branch and work invariance](HandoffBalance.lean) · [Endpoint and sign records](results.json)

The independently calibrated emission controls do change that complete material count. A reversible coupling takes the full three-mode occupied material into the originally vacant sector and transfers its three amplitudes to an initially empty spectral store. The entire 24-level map conserves energy for each calibrated set of frequencies. The stations measured each positive store frequency by interference with its vacuum relative to a quarter radar period. They then measured the emitted bin on fresh copies of the complete source. The two calibrations give mean released energies in **[0.99131, 1.00920]** and **[1.99152, 2.00862]** $\hbar$ per round trip over all sources and stations. The native angular frequency of the very same incoming material remains between 0.31999 and 0.76988 radians per round trip for each calibration. Varying the absorbing medium's measured central frequency changes the balanced assignment of the occupied-sector offset. A matched energy-transfer mechanism in the law, or a finite implication identifying that offset with a separately measured property, would fix the native comparison. [Independent radiation-bin calibration](CALIBRATION.md) · [Measured energy intervals](results.json) · [Same-sector work and passivity](../weighed_return/passive_reference/README.md)

The 99% simultaneous count bounds condition on the source, word and induced instruments. Combining them with the earlier 99% clock family gives at least 98% joint coverage. All starts on the post-formation stocks are included.

From the research repository root, replay the measurements and finite checks.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_03.clock_handoff --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_03/clock_handoff
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_03/clock_handoff/HandoffBalance.lean)
~~~
