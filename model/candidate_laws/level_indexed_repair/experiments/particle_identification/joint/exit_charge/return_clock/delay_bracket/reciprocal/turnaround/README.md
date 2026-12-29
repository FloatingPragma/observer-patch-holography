# One independent watch inside both turnarounds

**The same third observer can identify which of two answering stations waited for its marks.** On the +⅓ passage the watch is 33363974. On the −⅓ passage it is 32676871. Each watch reads its own uninterrupted notebook. Across four settings, the first and reverse responders' complete local sequences of incoming and outgoing door numbers are identical. Their two round trips always span one receipt count apiece. The watch distinguishes all four settings. [Observer records](books.json.gz) · [Independent notebook reader](read.py)

| Where the two watch pulses arrive | Whole watch intervals inside the middle's answer | Whole watch intervals inside the pilot's answer |
| --- | ---: | ---: |
| Both pairs after the terminal reply | 0 | 0 |
| Only inside the middle's turnaround | 2 | 0 |
| Only inside the pilot's turnaround | 0 | 2 |
| Inside both turnarounds | 2 | 2 |

### Which interval did the watch measure?

The original pilot-to-middle inquiry opens before release. One science grant drives the three ordinary signed payments. Their complete twelve-site task-price panels reproduce byte for byte, including the diverted third payment. The new apparatus starts after this prefix, or after clearance on the source-off copy. The same 16 grants at each of eight apparatus stations pay for the subsequent gates, relays and marks. At every gate an issue uses an ordinary rotating door and both ends record the payment. This measures a deliberately operated turnaround.

For the first answer, the tip asks its outside neighbour, the watch, for a completion mark. The watch returns the mark through the tip to the middle. The middle must receive that payment before answering the original pilot. Its answer doubles as the reverse inquiry. The pilot asks the **same watch** through two exterior stations. Its returned mark travels back through those two stations. The pilot receives it before answering the middle. Changing only the expected payer at either final gate suppresses that answer. On the source-off control all timing settings still work and the science prefix has zero transfers.

Inside each selected wait, a separate donor sends two pulses to the watch. Before each pulse the donor receives a payment from its own outside neighbour. The two pulse issues have consecutive dates at the donor, and their arrivals have consecutive dates at the watch. The measured **two** whole watch intervals run from receipt of the responder's inquiry to receipt of pulse two. The narrower interval between the two donor arrivals alone is **one** whole watch interval. The watch decodes the selection by counting donor arrivals before its marked return to the tip and before its subsequent return to the exterior relay. Late pulses follow a final paid completion report from the middle to the watch. That receipt proves their position after both direct replies. Every directed door has the same terminal traffic on the four matched settings.

Both signs, both tip doors, source present or absent, four crossed timing settings and two wrong-payer controls give 48 histories on each physical collar, widths 3 and 6. [Plan](PLAN.md) · [Native acquisition](acquire.py) · [Original reciprocal comparison](../README.md)

### How much of the trip can be propagation?

Express event durations in a common stationary timing description. Write E for elapsed time at the initiator from sending the direct inquiry to receiving the direct reply, and U for the part of the responder's service timed inside it by the watch. The sum S of the two direct transit times satisfies **0 ≤ S ≤ E − U**. This applies in both orientations on the same release, with the same watch. Alternatively, if the donor pulse spacing has an independently calibrated duration T in this description and the change in its one-way delivery time is bounded by δ, the interval between the two donor arrivals supplies U ≥ T − δ in an active wait. The native journals establish the enclosure and local dates. The duration calibrations remain open. [Finite upper bound](Turnaround.lean)

**Even exact watch dates and exact total trip durations leave a measurable ambiguity.** On every answering arm the reader constructs two strictly causal datings. In common arbitrary units the first gives total transit 2 in each orientation. The second gives 2 forward and 4 in reverse. Every station's receipt dates, every watch event and both initiators' elapsed round-trip durations agree. Only the last pilot issue moves, two units earlier within the same recorded receipt interval. Its service becomes shorter and its outgoing transit longer. Thus the width left by the final issue's unknown time still matters even after timing the work inside service.

A discriminating reading would bound the remaining responder service by ε in each orientation, including the time from the returned mark to the final issue. Then each measured trip gives **E − U − ε ≤ S ≤ E − U**. Disjoint intervals exclude one common transit sum. This control complements the [two-pulse Doppler test](../../../ranging/doppler/README.md) and the [separate gravity relay experiment](https://github.com/FloatingPragma/observer-patch-holography/blob/2664f6162ebe4093d5407506336ad34c19a3d69b/model/candidate_laws/level_indexed_repair/experiments/cut_variance/source_telemetry/held_work/source_amplitude/scale_transfer/radial_prediction/during_window/annular_pairing/local_gate/switched/unknown_exposure/delivered/shared_source/consensus/reciprocal_echo/README.md). A physical propagation time and the OW-02 recoil and OW-03 frequency calibrations remain open.

Run `python -IB acquire.py` with the simulator environment and `python3 -IBS read.py` with the standard library. From RER's `Lean/` directory run `lake env lean /absolute/path/to/Turnaround.lean`.
