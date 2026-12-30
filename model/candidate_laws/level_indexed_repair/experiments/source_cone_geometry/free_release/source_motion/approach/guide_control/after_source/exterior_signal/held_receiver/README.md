# A third observer predicts where a pulse will appear

Observer …788054 sent requests to emitters 8, 15 and 97. Before operating its optical detector, we published a forecast of which pulses it would see, through which door, and after how many marks on its own clock. The station’s separately surveyed guide predicted a **12.55° turn away from C** on its local sky at the higher work dose with C held occupied. When the returning pulse arrived, an independent survey on copies of that exact receipt gave **12.52°**. The [earlier receiver …788063](../README.md) saw the direction move toward C. The earlier untimed search had identified 8 as a promising emitter for this station. Its clock and capture angles, and the comparisons with 15 and 97, were held. [Sealed forecast](PREDICTION.md) · [Protocol](PLAN.md)

| Emitter | C absorbs the original drive | C sends the drive around its circuit |
|---|---|---|
| 8 | 18 transfers, return through port 1 after 9 marks | 22 transfers, return through port 0 after 11 marks |
| 15 | 11 transfers, return through port 1 after 5 marks | 26 transfers, stops at 109 |
| 97 | 10 transfers, stops at 109 | 10 transfers, stops at 109 |

All six paths, including their stops, matched the [forecast from separately purchased next-door measurements](preflight.json.gz), at launch marks 3 and 7 and on both Level 202 collars. Emitter 8 began each recorded free flight through its same door. Each return and each missed pulse can be followed from the last paid request to the last free receipt, through the signed entries at both ends of every contact. Keeping the source history fixed and changing C's occupancy at the receiver’s second clock mark reproduces all the exterior tickets. Catching the request at each emitter removes the free signal. The pulses from 15 and 97 are independent launches on copies. They use parts of the same local guide. [Complete optical books](books.json.gz)

**The angular test.** Before launching a pulse, each buyer made separate 96- and 192-grant work purchases on the prepared opening. After capturing the later pulse from 8, four buyers repeated this survey on copies of the recorded receiver entry, with the unused motor fuel withdrawn. At fixed present C holding, all six squared lengths among the receiver, the two last payers and C agree exactly across the two source histories at capture. These define one local tetrahedron in the Euclidean work description. The measured port change places the apparent direction farther from C. The tolerance of one degree was chosen before the optical run. On every forecast comparison the error was at most 0.33°. [Capture surveys](capture-surveys.json.gz)

| Current holding at C | Grants per buyer | Port separation, forecast / observed | Change in angle to C, forecast / observed |
|---|---:|---:|---:|
| Occupied | 96 | 74.95° / 75.25° | +11.95° / +12.28° |
| Vacant | 96 | 75.25° / 75.09° | +11.81° / +11.88° |
| Occupied | 192 | 75.17° / 75.29° | +12.55° / +12.52° |
| Vacant | 192 | 75.43° / 75.39° | +12.60° / +12.57° |

These figures use collar 18, where none of the 96- or 192-grant purchases reached an omitted neighbour. The interval measures a particular guide. The Euclidean chord interpretation supplies the degrees. Applying the sourceward sign measured at …788063 would fail this held comparison. A prediction from gravity still requires a source-to-propagation law on the independently calibrated optical geometry.

**What transferred from the clock model.** The fixed account from the first two receivers predicted all the observable return bins here. A stronger extrapolation failed. Giving *every* emitter the old first-issue date of 3/8 period after the trigger fits all returning pulses, but cannot date the complete records of the pulses stopping at 109. Keeping all request dates and a 1/4-period travel time and 1/4-period forwarding wait, emitter 8 requires a first-issue phase strictly between 1/4 and 3/4. The stopped paths from 15 and 97 require a phase strictly between 9/64 and 1/4. The two open ranges are disjoint. After inspecting the records, assigning phase 3/8 to 8 and 3/16 to the other two fits every ticket on every active arm, including the successful returns from 15. Each emitter keeps its phase through both source preparations. This reconstructed account leaves the microscopic transit time identical, although the station sees a different direction and a later arrival. [Order constraints and clock checks](read.py)

For the archive-only replay run `python -IBS forecast.py` and `python -IBS read.py`. In the native simulator environment, `python -IB preflight.py`, `python -IB acquire.py` and `python -IB acquire.py --survey` reproduce the three underlying archives. The verifier also checks the previously communicated digests of both the forecast and its input.
