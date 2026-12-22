# A held clock ratio for two unpolarized materials

**Two independent observers can measure a common elapsed material time on every finite word of internal seams at the registered \(Q_p=0\) setting.** One calibration fixes their relative rates at \((3+\sqrt5)/2=2.618034\). Both simulated laboratories predicted all three held words. Halving just the first hand's rotation failed all six comparisons. A separate change to the sector's energy offset left every native reading invariant. This closes the local material-clock criterion PATCH-01 on the stated apparatus. The full Compton-clock identification in OW-03 remains Partial. [Booking and spin-pair records](results.json) · [Finite ratio and identifiability](ClockRatio.lean) · [Registered choices](DESIGN.md)

| Held release in lab A | First hand, radians | Predicted from independent reference hand and calibration |
| --- | --- | --- |
| Three contacts on a changing material | [1.6353, 1.6453] | [1.6069, 1.6748] |
| Four contacts changing the rotation axis | [2.2147, 2.2280] | [2.1763, 2.2678] |
| Five contacts with changes of service orientation | [2.6707, 2.6872] | [2.6237, 2.7355] |

Intervals are simultaneous 99% bounds rounded outward. The fitted single-contact speed ratios were [2.5849, 2.6521] and [2.5850, 2.6524]. Each launch sends half of a maximally entangled pair on a triplet and stores the reference. A traveling port on its own gives uniform single-time spin probabilities. At each stop, two observers compare their spin signs in every combination of three calibrated axes. Terminal projections include the wrong-sector outcome. Nine signed joint means determine the rotation, including its orientation. The stocks for each stop and both hands are independent conditional on that word's public SWAP comparisons. All preparations, scheduled services at port zero and reference analyzers are supplied. [Detector and count decoder](__main__.py) · [Independent delayed-pair calculation](test_clock_standard.py)

For either triplet \(b\) the rotation angle on an ordered internal seam is \(k_b s\sqrt{4+s^2}\). The same nonnegative function of the local contrast multiplies both constants. The initial calibration fixes \(k_0/k_1\), and the coordinate law gives its exact value. The sum of the incremental angles consequently has that ratio on every word with positive reference duration. Each increment comes from two observed consecutive rotations, so a change of axis cannot erase an earlier turn from the elapsed reading. Standalone terminal rotation measures a different quantity. The one 99% count guarantee covers every held forecast and control on both acquisition streams, conditional on the posted settings. Different frame identifications or intercell gateways have their own rate laws. [Generator and geometric premises](../../../SPEC.md#time-read-from-local-seam-completions) · [Angle identity](../MaterialClock.lean) · [Finite sum implication](ClockRatio.lean)

## What the frequency says about rest energy

On the same releases, multiply the first-sector branch of the service by a scalar phase equal to half the second hand's angle. The first sector then has a different assigned energy offset against the other-sector host. Its internal gaps and all native spin, sector and booking probabilities agree exactly with the original at every stop. Every finite adaptive tree of such native instruments has the same probabilities because each branch phase cancels before the next published decision. A separate coherent path interferometer that supplies one reference arm resolves the imposed offset. On the longest word it reads [0.51144, 0.51191] and [0.51249, 0.51296] radians in the two laboratories. The registered spin-pair instruments recover the original clock rate in both cases. [All native record events](../../row_02/BranchPhase.lean) · [Bypass and native counts](results.json)

A physical rest energy for this cross-sector defect requires an independent observable sensitive to the energy of its formation against the host. A proper-time assignment to the same release and self-starting oscillation of the identified excitation are also open. The complete finite clock conclusion applies to the two prepared reference stocks at their shared internal contacts. [Full OW-03 criterion](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L103) · [Other OW-03 release controls](../README.md)

From the RER root run the following commands.

~~~sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_03.clock_standard --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_03/clock_standard
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_03/clock_standard/ClockRatio.lean)
~~~
