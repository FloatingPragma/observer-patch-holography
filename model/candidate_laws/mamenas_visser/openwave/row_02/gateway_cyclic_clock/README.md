# A phase shell on the booked native gateway cycle

On both archived releases, two simulated stations measured opposite rail displacements and a repeatable temporal phase at zero winding and at two opposite pairs of nonzero windings. Separate spatial and standing-clock readings predict the held one- and two-period fringes on all three marked rungs. This establishes the finite phase shell on the scheduled, accepted cycle. [Design](DESIGN.md) · [Counts, schedules and calibration](records.json.gz) · [Filter and clock identities](CyclicClock.lean)

The acquisition reloads both full marked exit rails from the same level-12 and level-13 [optical preparations](../gateway_optical/README.md). It retains both launch phases and all 46 original gateway histories. The common archived clear orbital is an idle spectator. The cycle sites use supplied alternating orthogonal clear standards. This replaces the four preexisting marked occupations on each chosen cycle with clear standards outside the travelling mark. The loaded position, rung and idle reference are prepared coherently. On the idle arm, the same marked material waits in a separate register. The admitted code therefore carries one mark across the ring and the idle reference combined.

| Source | Ten successive ports on the actual peer graph |
| --- | --- |
| Level 12 · home cell 4194413 | 1, 5, 0, 7, 6, 2, 3, 4, 9, 8 |
| Level 13 · home cell 16777454 | 0, 1, 5, 4, 2, 3, 6, 7, 10, 11 |

Each full period uses alternating native matchings of these ports. First the pairs are (0,1), (2,3) and so on in cycle order. The second matching starts at (1,2) and closes the cycle from its last port to its first. Keyed out-and-back records test each scheduled link. Length is measured in chart steps and time in scheduled periods. The zero-coin pulse control reads one step of travel in opposite directions from the two starting rails. Repeating the first matching instead parks both pulses.

## The same tape for the moving packet and idle reference

For a pair of clear standards \(u,v\) in their old order, the resulting common clear reference after exchange has order \(v,u\). The local acceptance spaces are the span of the new clear standard and the entire marked triplet. The instrument reads **one joint bit** for membership in the product of those spaces. It retains the complement coherently on a stay. The two underlying local answers are never registered. This is essential when the mark might be at either endpoint or in the idle register.

After correcting the registered endpoint turns, the full branch maps are \(I/2\) on a stay and \(sS/2\) on an exchange. Here \(S\) exchanges the two full registers and \(s\) is the comparison sign. The branch calculation checks both clear orientations, vacuum and all three marked basis states at either endpoint, on every booked seam. The finite filter identity then applies over that span with any idle reference. Both signs and both dispositions have the same weight. A cap of six attempts per pair gives completion probabilities 0.85429 and 0.72981 after one and two periods per gateway arrival, respectively, within the measured bounds. Failed gateway starts and all timeout slots remain in the bank. The receipt includes separate literal signed retry examples. [Finite filter and retry equations](CyclicClock.lean) · [Earlier two-layer receiver](../parallel_native_band/README.md)

## What the clock measures

The supplied local coin exchanges amplitudes between the two rails at half the measured marked-rung angle. It acts within the one-mark code and leaves the alternating clear standards and the idle arm fixed. The active arm sees this coin before and after the two native matchings. On the accepted rung \(r\) and winding \(q\), the period is \(U=C\,\mathrm{diag}(e^{-iq},e^{iq})\,C\), where \(C=\exp(-irgX/2)\) and \(X\) interchanges the rail amplitudes. Its half trace is \(\cos(rg)\cos q\). Separate cyclic quadratures measure \(q\), and independent seam clock counts measure \(g\). The active–idle Ramsey comparison reads the real return amplitude, namely \(\cos E\) after one period and \(2\cos^2 E-1\) after two. These determine the magnitude of the principal phase of the period. [Finite OPH phase-shell theorem](../../../../../../Lean/Screen/OPHScreen/ClockedMatterWaveRecords.lean) · [Complete clock and spatial acquisition](measure.py)

| Cyclic winding | Simultaneous principal phase intervals in radians per period across stations, sources and launches |
| --- | --- |
| 0 | Circular rungs 0.324–0.348, axial rung 0–0.115 |
| ±1 turns in five steps | Circular rungs 1.269–1.280, axial rung 1.249–1.265 |
| ±2 turns in five steps | Circular rungs 2.433–2.446, axial rung 2.500–2.526 |

Across held times and both travelling and parked spectra, the largest absolute fringe forecast difference is 0.00378. The largest difference of the independently read cyclic phase from its setting is 0.00213 radians. Copying the load flag before the clock makes the temporal comparison consistent with zero. The count banks use \(2^{27}\) original starts per setting and retain the classical history, timeout slot and signed detector bin at each independent read. Simultaneous 99% intervals propagate the spatial and seam-clock calibration errors through the two-period polynomial.

The result supplies evidence for a source-matched finite phase shell using a native countershift and the declared supplied apparatus. It leaves a physical longitudinal impulse and a free energy comparison on that same band open. The packet uses a measured chart phase and scheduled time, with no physical mass scale or target masses.

Read-only replay from the RER root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_cyclic_clock.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/gateway_cyclic_clock/CyclicClock.lean)
~~~
