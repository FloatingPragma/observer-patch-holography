# Two neutral collector records with a calibrated work store

Both simulated stations recorded a lower charged daughter, an actual mark transfer and two individually excited clear collectors in **513,225** active runs. Every such event used positive work from the supplied store. The independent clock bounds require at least **1.08437 radians per tick** of work whenever both collectors rise from their ground references. The cold graph has no two-collector edge on this measured clock and source. [Protocol](DESIGN.md) · [Complete same-event detector records](records.json.gz) · [Finite work implication](TwoCollectorWork.lean)

The marked sources are the 240 held level-12 and level-13 singleton donors from My Passport. The stations herald each marked rung separately, on copies of the actual parent. Each donor uses its first incident triangle and two separately prepared clear ground references. Both marked and clear clocks use the ordered native (0,1) seam references. The retained comparisons are the three edges of the triangle. The active arm applies the native registered turn after a negative comparison sign. The idle arm parks those turns and keeps the comparison signs. The timing and choice of reference are part of the declared instrument. [Held source excerpts](../held_daughter_order/sources.json.gz) · [Independent gap instrument](../../row_09/native_energy_transfer/README.md)

The final read records the sign word, the marked location and rung, and each of the two clear rungs at its own address. The three site rotors use opposite field polarity at the two stations. The two work registers read signed changes of the store in marked and clear clock-rung units, independently calibrated by known shifts. The common terminal product read runs in the basis in which these effects commute. The receipt compresses this joint record by listing each deterministic meter tuple once per station and parent. It preserves the two clear slots in local triangle order, which assigns a physical address to each excitation for every terminal marked location.

## Why the work read matters

The meter is a supplied energy-register extension of the three active turns. In the common rung basis, each term of a turn translates the store by the difference between its input and output readings. Thus the total shift along a term is the input energy minus the final energy. All paths leading to the same final rung word share the same shift. They still interfere. The code verifies this composition by applying the actual full face operators in nonzero work-Fourier settings before acquiring counts. An independent standard checks each signed work bin on its unwrapped domain. [Fourier detector and full-sector checks](measure.py)

| Active event at a new marked location, with both clear collectors excited | Observed events |
| --- | ---: |
| Middle marked rung to bottom rung | 251,284 |
| Upper marked rung to bottom rung | 4,554 |
| Upper marked rung to middle rung | 257,387 |

These raw downward edges would order the three rungs if the work record were discarded. The active face also gives reverse edges. The ledger distinguishes the two independently read positive neutral energies from the smaller charged loss. Once the independently measured first clear spacing exceeds the maximum charged drop, every two-collector record requires a store decrease at least \(2g_{\mathrm{clear}}-2g_{\mathrm{marked}}\). The finite ledger then excludes a zero-work version of the displayed event on this instrument, including events too rare for another finite count sample to resolve. The idle arm registered no new clear excitation.

In the sensitivity controls, the apparatus loads one sealed native emitted excitation or two independently collected copies and parks the turns. Mark and neutral outputs are all read at the final sites. One loaded product can leave by either clear slot and never gives both positive readings. Both readings are positive on every admitted two-product control. The stored numbers are matched-source simulations, with independent counts for the two separate preparations. [Original emitted product and admission law](../../row_09/current_attachment/README.md)

These records distinguish two individually collected excitations, mark transfer and supplied work on the same measured event. The measured exclusion concerns the commissioned three-rung spectra and word. A passive decay with a different independently measured neutral product spectrum remains outside this premise. No masses enter the preparation or the analysis. [Related cold one-seam graph](../decay_graph/README.md)

Replay from the research repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_11.two_collector_work.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/two_collector_work/TwoCollectorWork.lean)
~~~
