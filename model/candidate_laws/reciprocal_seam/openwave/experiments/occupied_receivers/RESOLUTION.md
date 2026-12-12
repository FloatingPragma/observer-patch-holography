# How accurately can two distant listeners resolve a split?

**Design of the independent check.** [Early inversion](../../row_01/remote_charge/DESIGN.md) of the radius 3,000 chart uses the first four linearly independent scalar readings. The inverse amplifies a bounded reading error by more than four billion at one contact. This check uses the same geometry and two listener records. The charges, field step, digest and published history are known. There is no prospective acquisition.

Use a fixed longer window of 64 field updates, the first power of two above twice the chart's 27 face count. This choice bounds the rational calculation. Use only the contacts selected by the archived material receipts and the blank initial face preparation. Treat every visible amplitude as an arbitrary real number. With deterministic errors of at most 0.001 raw unit per receiver reading, ask whether each amplitude can be resolved within 0.1 raw unit. The tolerance separates a 1.5-unit half from either 0 or −3. Exclude no alternative without a separation at that resolution. Demand a matching attainable bound on worst-case error. Use the original two successive signed updates directly. Check the reconstruction against both copies of all 3,001 appointments, with a common half split, a changed invisible launch and a disagreement between copies as controls. A successful calculation tests the identifiability of these six sources, with no implication that the law selects their electric values.

## What the listeners resolve

For the four visible contacts, the maximum reconstruction error is **below 0.024 raw unit** when every signed reading has error at most 0.001. Both −1.5 and +1.5 lie outside all four intervals. The exact simulation admits a zero. At finite precision an unresolved small charge can give the same rounded readings.

A is the reader on 1597173408 → 1597173411 and B on 1597173328 → 1597173456. Each number after A or B counts updates of the aperture's free electric comparison. All addresses below are offsets from the Level 202 base. The gain multiplies the individual reading tolerance. Each gain is rounded **up** to three decimal places.

| Former vacancy | Four readings | Worst-case gain | Exact transfer |
| --- | --- | ---: | ---: |
| 1597173417 | A12, B53, A62, A63 | 10.221 | −3 |
| 1597173462 | A30, A31, B32, A63 | 19.814 | −3 |
| 1597173474 | B52, A60, A61, A64 | 23.381 | −3 |
| 1597173587 | B14, B24, B44, B52 | 7.048 | 0 |

## Why the error bound is sharp

Let M take any four real source increments to the 130 signed readings. Construct its columns by applying the two updates of the [electric rule](../../../SPEC.md#electric-seams) to one unit impulse at a time. Store the electric numerator at denominator 9 to the power n. The next magnetic numerator at denominator 3 times that power is nine times the previous magnetic numerator minus the oriented electric sum. Add those magnetic numerators along each directed boundary to nine times each electric numerator. These two integer steps give the exact next readings.

For one contact, restrict M to the four indicated rows R. The corresponding row w of the inverse recovers the source from those four measurements. Its total absolute weight g bounds the error by g times the individual tolerance. To see that even a nonlinear estimator using all 130 readings cannot improve the worst-case bound on arbitrary real launches, solve Rz = sign(w). [The rational verifier](resolution.py) checks every entry of Mz has magnitude at most one and the chosen coordinate of z equals g. With measurement tolerance ε the two launches x + εz and x − εz can both produce the observed record Mx. They differ by 2εg at the chosen contact. The argument applies to each coordinate separately. Restricting the possible charges to a known alphabet changes this estimation problem.

The four recovered values predict all 6,002 signed readings in 3,001 pairs, including both records at update zero. The calculation also checks every facing copy. Giving the two invisible sources arbitrary impulses of 17 and −23 preserves every prediction because neither seam touches any active face or receiver. A half at every visible source fails the test. Unspecified initial voltages on other seams invalidate the four-source inference. The [primary experiment](../../row_01/remote_charge/README.md) supplies that control. The face chart and initial preparation are different from the [occupied receivers](README.md). The two experiments share an electric calibration.

The [aperture record](../native_record_provenance/windows.json) identifies release `20261203-electric-seams-v1`, face manifest SHA-256 `7bbcf703f38dd5a5d26556cb51a6966464fdfc934407ff25dc902d7dd3281bca`. The [short record](listeners.json) stores the first 65 pairs of signed numerators in raw units. From this directory run `python3 -B resolution.py` with SymPy. For all appointments add `--archive "$ARCHIVE"` with the observations root in the [run guide](../../../RUNS.md#local-data-and-collider). The optional SciPy search with `--search` proposes four readings per contact. The proof uses only the given rows and exact arithmetic.
