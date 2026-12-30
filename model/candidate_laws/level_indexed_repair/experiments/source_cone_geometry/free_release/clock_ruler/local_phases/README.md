# Two observers date the same echo on separate motors

H pays for five science grants on the quiet Level 202 preparation. H and the reflector each count receipts from their own independently funded motor. H's first motor receipt triggers the science funding. [Earlier caller-only clock](../../../../particle_identification/energy/recoil/shared_motion_reading/echo_clocks/third_port/README.md)

| Reflector and preparation | H issues | Reflector receives | Reflector replies | H receives |
|---|---:|---:|---:|---:|
| T, all three preparations | 1 | 1 | 3 | 3 |
| X, donor-formed C | 1 | 1 | 2 | 2 |
| X, vacant or directly funded C | 1 | 1 | 4 | 4 |

**X records one motor tick between receiving and replying on the donor-formed preparation and three on both controls.** H records the same one-versus-three difference for its round trip. The receiver's local handling can account for the entire difference in integer counts. The four entries are two pairs of local dates.

**A constant travel time fits.** We kept both motors running until H and the reflector each recorded a further tick. Those two measured receipts bound the event times inside the final motor intervals. B and C remained silent throughout. Set one H motor period equal to one time unit. With equal uniform motor periods, equal origins and ⅛ unit per science leg in both directions, every signed science and motor event fits. One explicit account gives X a handling time of ⅞ on the formed preparation and 2⅞ on both controls. T takes 1⅞ on all three arms. The varying receiver wait explains the entire difference with a fixed propagation time. [Bracketing receipts](bracket.json.gz) · [Exact date check](fit.py)

More generally, assign the reflector's j-th turn the date o + qj and each selected science leg a shared duration d. Requiring one calibration to fit both edges and all three preparations gives sharp open marginal bounds ⅓ < q < 2, −3 < o < 2 and 0 < d < 1. These bounds are separate projections of a joint feasible set. At the example calibration the formed X handling time can lie anywhere between 0 and 1¾, and the control handling time between 2 and 3¾. With strict event dates the intervals exclude a common handling time. Each fit uses uniform motor periods, stationary reciprocal science propagation and source-dependent handling. Absolute time in seconds and optical distance in meters require further calibration.

A [new five-grant pulse initiated at T](reversed/README.md) tests the same two standards in reverse. The original equal-rate calibration survives and another forward-compatible calibration fails. Including both directions on T narrows the common motor-period ratio to ½ < q < 2.

**A held change of clock origin.** The first forecast failed. Buying one complete reflector motor turn in advance reproduced every raw science and clock word through the reply. That motor already made the first turn before H's motor in the original opening. We then forecast that buying two turns in advance would raise only the two reflector dates by one. All twelve source-and-mount combinations reproduced that change on both collars. The two X dates on the vacant preparation moved from 1 and 4 to 2 and 5, while H still read 1 and 4. [Plan and sequence of forecasts](PLAN.md) · [One-turn books](advance.json.gz) · [Two-turn books](two.json.gz)

**Instrument controls.** H's motor is …788041. At T, motor …788132 leaves every original signed science entry intact when its paid ticks are removed. Motor …788058 gives identical dates while changing ordinary payments and fails that control. Both X mounts (…364114 and …788056) preserve every science entry. Each deposited motor grant is collected at its payee before further ordinary service. Each motor pays eleven complete turns without science. B and C remain silent and retain their full opening bids in every trial. [Native books](books.json.gz) · [Independent bilateral reader](read.py)

**Relation to modular time.** The held test establishes the origin and unit of a locally recorded turn count. A uniform elapsed duration for each turn remains a physical assumption. On the commutative algebra of journal readouts alone, conjugation by a faithful density matrix in that algebra fixes every readout. To identify a measured tick with modular phase, an observer needs a phase-sensitive observable and reference state on the larger observer algebra. The finite intertwiner theorem tests transfer of a frequency once those local spectra are known. [Law and clock convention](../../../../../SPEC.md) · [Modular frequency comparison](../../../../../../../../Lean/QFT/ModularClockComparison.lean)

Run `python3 -ISB read.py` and `python3 -ISB fit.py` for both widths. In the simulator environment run `python -IB acquire.py`, then rerun with `--phase`, `--two` and `--bracket` for the held phase and bracketing archives.
