# Test the original material ports as the refresh energy sink

On the 409-owner level-202 cut, the replay regenerates **4,711,680** internal comparison bits, both copies of **27,648** authenticated gateway words, and **471,168** detector bits. The 1,000-sweep centre independently gives **240,000** internal comparison bits and **24,000** detector bits, with exact agreement on the common 48 sweeps. The replay consumes recorded boundary words when the external observer is outside the aperture. [Design](DESIGN.md) · [Replay and independent detector banks](records.json.gz)

The archive keeps the comparison words as addressed data. The Python and CPU formation routines publish those words and optical detector records. Their returned measurements have no separately encoded supply or heat value. The spectral readings in this experiment are made on declared fresh copies of the reproduced material. [Native controller](../../../../../../experiments/mamenas_visser_formation/dynamic_slice.py) · [Compiled comparison](../../../../../../experiments/mamenas_visser_formation/lss202_cpu/kernel.cpp) · [Recorded write and reset cycle](../refresh_cycle_ledger/README.md)

## Use an independently clocked native energy at each port

Each port uses its first incident native seam at four negative signs as a three-line ruler in its own sector. Both stations compare its line spacing in phase and retain all three line populations before and after the full final sweeps at the centre and the first wide owner. The limits from both stations enclose zero signed mean at every port. Before and after each local update, the replay tests the same conditional spectra over the entire two archives. The wide cut has **2,473,632** such spectra, with **1,001,515** local updates that change the measured outcome law by more than one part in a billion. The largest total variation between the before and after spectra is **0.77064**. The two outer line populations agree on every enrolled conditional spectrum.

For the declared native preparation and real turn matrices, the one-port material is real in its sector frame. Its two outer clock lines are conjugates, and the measured excess over the central energy is the calibrated gap times the difference of those two probabilities. The finite implication makes the summed rotor-work change exactly zero on these ports. This permits changes in populations and energy fluctuations. The positive mean of a proposed inclusive sink would require a further work or heat reading. [Finite mean and ledger implications](MaterialSink.lean) · [Independent count decoder](verify.py)

## Check a separately paid transfer

On the final centre preparation at port 10, a supplied two-level store pays a gap when a lower or middle material line rises to its next line. The store and the local energy counter read the same event and retain the nontransferring branch. Both stations resolve mean work inside **[0.16775, 0.16867]** chart energy units per original start. This supplies a detector response at the same local gap while keeping the authenticated native material comparison independent.

The experiment excludes these native mean rotor energies as the sole receiver of a positive refresh payment on the enrolled apertures. The physical controller sink and a proper strain measurement on that same preparation remain open for OW-26.

From the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.native_material_sink
.venv/bin/python -B model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/native_material_sink/verify.py
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/gravity_geometry/row26_stationarity/native_material_sink/MaterialSink.lean)
~~~
