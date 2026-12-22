# Does the freely traveling charged material keep a common orbital clock?

**Both observers can read an individual donor's rotation when they keep its route. With a freely sampled next seam and a fixed comparison reference, the 18 sphere singletons lose their common orbital time signal.** This holds whether observers count every incident encounter or only the negative signs that book an active turn. A finite argument proves that neither transfer has a nonconstant orbital mode of unit modulus. It therefore excludes a persistent uncorrected orbital frequency on this autonomous contact schedule, including beyond the 128 measured ticks. [Finite proof](PROOF.md) · [Individual source curves and outcomes](results.json)

| Reading on the actual one-mark sources | First lab | Second lab |
| --- | ---: | ---: |
| Negative final SWAP at 128 encounters, range across 18 donors | 0.33184–0.33439 | 0.33129–0.33479 |
| Negative final SWAP at 128 negative ticks | 0.33123–0.33521 | 0.33175–0.33512 |
| Direct parked comparison after eight negative signs on freely logged routes | 144 / 576 | 136 / 576 |
| Negative comparisons after undoing the recorded eight turns on independent routes | 0 / 576 | 0 / 576 |
| Positive-sign moves in all 1,152 logged routes per lab | 4,487 | 4,691 |
| Complete terminal optical pairs against a clear reference, all with exactly one marked output | 84,579,732 / 84,934,656 | 84,579,351 / 84,934,656 |

Each donor returns from an actual post-formation orbital replay of its archived cell bytes. The source population is all nine singleton cells in the first 4,096 addresses of each previously sampled level-12 and level-13 sphere. At each local encounter the marked port chooses a uniform interior neighbor and a fair booking orientation. The two observers register the comparison sign and read where the mark actually went. Both choices, including a move on a positive sign, enter the next service. This is a supplied time-homogeneous schedule within one cell. It requires no prescribed repeating word. The terminal read compares the returned stock with a parked launch copy and checks the sector labels through the existing calibrated optical spectrometers. All missed optical deadlines are in the data. [Source and previous marked timing](../../row_04/sphere_coincidence/README.md) · [Registered design and budgets](DESIGN.md)

For level-12 cell 4029, port 3, the first lab's negative fractions at 0, 1, 4, 16, 64 and 128 encounters were **0, 0.0173, 0.0753, 0.2208, 0.3298 and 0.3337**. Counting negative signs instead gave **0, 0.0349, 0.1413, 0.3003, 0.3340 and 0.3325** to the displayed precision. The settling value 1/3 is the negative actual SWAP probability for a tracial triplet compared with a pure mark. The transient permits finite-range timing from repeated measurements. The complete waiting-time histograms retain every launch and an overflow bin; the separate tracked paths supply the actual sequence, comparison, endpoint and waiting time together. The 1,152 paths per lab reached their eighth negative on 18,105 and 18,507 total encounters, respectively.

The same donor distinguishes a driven turn. We repeatedly book a fixed native seam in one orientation, keep each first failed positive sign and sum over the two possible sharp mark locations in this control. The weakest individual peak was **0.14118 and 0.14380** negative probability given the sign herald. After the simultaneous sampling allowance, the smallest peak lower bounds over all 18 donors were **0.09597 and 0.09806**. An independently prepared transverse orbital was a separate rotating calibration. Returning a known path to its origin in the *orbital frame* uses measured conditional rotations and an external inverse operation. Reversing the physical booking itself is generally a different operation. [All initial starts, failures, optical bins, and tracked routes](counts.json.gz) · [Native backtracking measurement](../../row_01/gauge_flux/README.md)

The measured real traceless orbital sector has 60 components. The largest computed eigenvalue moduli are 0.93184603 per encounter and 0.86149121 per negative tick. These are numerical attenuation scales. The independent exact proof of the missing peripheral frequency uses the actual opposite seam rotations and two nonparallel axes. It covers the full complex orbital matrix on the specified one-mark address space. Whether another freely operating native instrument, spatial environment, or composite excitation supplies a calibrated observer frequency remains open. **OW-03 stays Partial for the physical Compton clock.** The earlier four source-resolved timing lines and their supplied repeating word retain their established finite scope. [Full numerical mode lists](modes.json) · [Earlier timing and charge](../../row_06/charged_singleton/README.md)

These development experiments comprise 726,665,472 simulated original launches across the two laboratories, including the independent waiting banks, control launch refusals and 2,304 complete individual routes. The 99% simultaneous Hoeffding half-width for an original rate at 2¹⁸ is 0.005708. Conditional control intervals use their actual survivor counts. Coverage conditions on the two archived screens, the instrument, and the stated scheduler. No electron or SI scale is an input.

From RER the first command uses standard Python only. The full producer reads and checks the archived receipts. Its explicit `--write` option regenerates this study's public development files.

~~~sh
D=model/candidate_laws/mamenas_visser/openwave/row_03/free_carried_clock
python3 -I -B "$D/headline.py"
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_03.free_carried_clock.measure
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$D"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$D/FreeClock.lean")
LC_ALL=C shasum -a 256 -c "$D/SOURCE_FILES.sha256"
(cd "$D" && LC_ALL=C shasum -a 256 -c MANIFEST.sha256)
~~~
