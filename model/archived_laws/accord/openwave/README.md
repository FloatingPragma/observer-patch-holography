# Accord particle and field tests

[Scorecard](../SCORECARD.md) · [Registered rule](../README.md) · [Matched histories](../HISTORY.md)

**The strongest particle evidence is a moving load before
settlement.** One double moves 27 times. Its mark predictions
improve when observers follow the memory across a change of load.
Every initial deviation disappears. The additional [onward
comparison](ONWARD.md) shows how an earlier probe setting affects a
later move. No earned OpenWave marks or change of pin follow.

## What each experiment tests

| Question | Reading on Accord | What could change the assessment |
| --- | --- | --- |
| 04, 08 · Can the same excitation be followed? | The [twenty tracks](TRACKS.md) include 59 moves and ten cancellations. Swapping names at like encounters changes 13 paths. | Identify a repeatable free survivor through an independently chosen window. For a cancellation, predict the signals of independently calibrated energy receivers. |
| 01, 12, 20, 22, 23 · What measures a charge? | [Complementing the loads](../HISTORY.md#which-sign-is-moving) preserves the clocks. At fixed probe signs the [onward test](ONWARD.md) is insensitive to source sign. | Compare reversible work with the source reversed and absent, measure a unit on a cut and vary calibrated range independently of the detector setting. |
| 02, 03, 05–07 · What is carried? | A mark can predict the next mark at a new home. A supplied spin label can persist after the load disappears. A fresh disturbance can account for the directional response. | Compare energy and recoil with autonomous phase recurrence, a static dipole with precession, and rotation or exchange with a coherent reference. Keep a stationary detector control. |
| 09–11, 13–18, 24, 25 · Are there distinct species? | The preparation supplies a spin sector and initial cost. The final cost can change within a sector. The same binary balance operation ends every track. | Require detector labels independent of initialization and distinguishable daughter, binding, spectral or flavour measurements on the same identified preparations. |
| 19, 21, 26–28 · Which geometry fits? | The [clock controls](../GRAVITY.md) give opposite shifts for one spin sector. The [work calculation](../WORK.md) requires separately measured volume and stress. | Put the same source under independent clocks, ranging and free motion. Predict held light and motion readings before inferring a common geometry or gravitational strength. |
| 29–31 · What propagates? | At single loads there is no memory exchange. [Contact communication](../HISTORY.md) is still possible. Internal star costs are available by preparation and terminal measurement. | Track two transverse responses, a freely propagating massive phase and bound-state lines using calibrated clocks and ranges. |

## Why the particle work continues on Duet

The comparison uses the same published reading for both laws.
The openings differ, so equal behaviour on one sector cannot be
inferred from raw counts. Each entry below names its own evidence.

* **Persistence.** Accord's [balanced opening](TRACKS.md) loses all
  signed loads. [Duet's standard balanced openings](../../duet/openwave/CUT.md)
  do too. Duet also has a [balanced lower-reserve control](../../duet/openwave/row_04/CONFINED.md)
  with a surviving separated pair and a separate [single excess](../../duet/openwave/row_04/MOBILE.md)
  that travels indefinitely. The registered Accord run has neither
  preparation. Its result leaves untested excitations undecided.
* **Interaction and phase.** On Accord, early axes help predict
  receiver marks. Changing the sign in the matched comparison has
  no effect. Duet's [two-gate comparison](../../duet/openwave/SPLIT.md)
  changes probe admission and work under a sign reversal. Independent
  [phase answers](../../duet/openwave/WORK_PHASE.md) respond to the
  same signed work on the opposite hand. The electrical normalization
  is unresolved on both candidates.
* **Limits.** Duet's [clock control](../../duet/openwave/CYCLE.md)
  and [range test](../../duet/openwave/RANGE_TEST.md) leave rest
  energy and physical force open. Neither law has demonstrated
  the species, transverse radiation and common geometry needed to
  complete the benchmark. Accord would merit renewed priority if
  its directional memory predicted free motion after averaging the
  probe axes, or identified a lasting matter or radiation signal
  on these same records.

From the repository root run

~~~sh
python -m model.candidate_laws.accord.evaluate_law --check
python -m model.candidate_laws.accord.evaluate_law --criterion OW-04
python -m pytest -q model/candidate_laws/accord
~~~
