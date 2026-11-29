# A switching meter on the supplied optical converter

Two simulated observers obtained one optical quantum by two routes on each of the same four unfiltered level-13 cell-0 preparations. In the first, a one-rung switching meter topped up a one-rung work store. In the second, the work store started full and the switching meter stayed empty. A common two-rung converter did the final transfer. Each successful conversion left both meters empty. Failed trials returned both initial levels. The added switching meter accounts for the difference in the store deliveries.

| Port 1 comparison | Converted starts, A / B (262,144 per station per setting) | Optical gain minus store and switch deliveries, station A | Station B |
|---|---:|---:|---:|
| Store 1 + switch 1 | 131,444 / 131,509 | [−0.0410, 0.0256] | [−0.0351, 0.0316] |
| Store 2 + switch 0 | 131,018 / 130,978 | [−0.0425, 0.0241] | [−0.0371, 0.0296] |
| Changed one-rung converter, store 1 + switch 0 | 131,339 / 131,050 | [0.2214, 0.2659] | [0.2259, 0.2704] |

Intervals in chart energy units per successful conversion (ℏ = 1), rounded outward. Each station calibrates the photon, both store transitions and the switch transition by its own two-quadrature Ramsey counts. The nominal optical spacing is 0.5 and each store or switch spacing is 0.25. A family of 16 simultaneous signed-mean Hoeffding bounds gives 99% counting coverage conditional on the stated phase protocol, chart period and principal frequency window. Propagation uses interval subtraction across the actual deliveries. Shared dial calibrations give identical endpoint bounds at all four ports of one station.

## Source and comparison

The input comes from the same source extractor as the [zero-dwell converter](work_store.py), with the adjacent clear reference, the archived weak-word contrast and the original source digest recorded in the [joint counts](switch_counts.json). Each port and setting has separate seeded draws at each station. The initial material and optical readings are occupied and dark. Each terminal bin records the sector, photon count and both meter levels. Refused conversions are retained. The replacement implements a switch as a resonant rung exchange before and after the original pulse. The work store and switching meter have separate readouts. The original one-rung pulse remains as a changed-apparatus control. Attaching the idle switching meter to that original pulse still leaves approximately +0.25 chart units unaccounted per successful trial. Replacing it by the top-up and common two-rung pulse resolves the offset for the replacement apparatus. A top-up rung is observed moving between meters. There is no separate sensor of energy required by an external device implementing the prescribed coherent gate or its timing. Emptying the switch before the top-up or disabling conversion gave zero photons at every port.

## Finite implication and scope

Let w and c be the measured store and switch rung numbers and p the photon number. In nominal rung units the measured energy is D = w + c + 2p. The top-up interchanges (w,c) = (1,1) and (2,0), so it preserves D on every register. The two-rung rotation couples only the occupied/dark/store-2 orbital to the clear/bright/store-0 orbital on each switch level. Those have identical D. The orthogonal complement is fixed. Each pulse angle therefore commutes with D. Their composition preserves D, including while each interaction angle varies; the observed total closes for the supplied meter Hamiltonian. The changed one-rung pulse instead changes D by one on a converted branch, as the meters resolve.

This is evidence that the same material can trigger conversion of energy already supplied by the two meters. The construction chooses the couplings. To see what it establishes about material energy, add an unknown ε per occupied material record to the proposed total. Every successful two-rung conversion then changes the proposed total by −ε while all simulated record probabilities remain identical. Declaring that augmented total conserved would impose ε = 0. An independently established law-native total connecting the meter readings to the occupied–clear energy, or a different independently calibrated mass implication, is still needed for OW-02. The current construction also supplies pulse scheduling and coherent mode selection. No physical acquisition or absolute electron rest energy follows from these chart readings.

Run from the RER root:

~~~sh
.venv/bin/python -B -m model.candidate_laws.mamenas_visser.openwave.row_02.conversion_calibration.switch_work
.venv/bin/python -B -m pytest -q model/candidate_laws/mamenas_visser/openwave/row_02/conversion_calibration
~~~
