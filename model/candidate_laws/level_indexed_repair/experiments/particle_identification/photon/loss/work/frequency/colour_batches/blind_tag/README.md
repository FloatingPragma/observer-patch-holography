# Can the receiver identify the incident colour and measure its energy?

**Yes for the mounted chamber field.** Ada and Bea received both output reports of one fixed frequency analyser exposed to a single mixed field. The analyser had no input telling it the emitter setting. Independent spatial sensors on the accepted fields put the red-channel excitation energy at **0.067945–0.070997** and the higher-channel energy at **0.091722–0.095841** chamber units. Comparing equal normalized accepted fields, four higher energies exceed five red by **0.027161–0.028387**. Both energy readings come from the same mixed-field exposure. [Paid books](books.json.gz) · [Independent reader](read.py)

### 2a · The colour tag and its losses

Reproduce the mounted source from its single localized opening. Retain the actual outgoing s and d arrays at the original encoder and verify all fifteen old words on every arm against both observers at both levels. Feed only the resulting field into the receiver. On every exposure the receiver applies the same two three-stage filters, centred on the independently commissioned red frequency and its higher partner. Both filters use the same input. The transmitted powers have a common passive normalization. [Source, radial operator and red calibration](../../../../../../../../openwave/chamber/line_weights/pulsed/README.md)

| Incident chamber field | Red-port intensity | Higher-port intensity | Unaccepted intensity |
|---|---:|---:|---:|
| Red standard, normalized | 0.389223 | 0 | 0.610777 |
| Higher standard, normalized | 0 | 0.252918 | 0.747082 |
| Equal-amplitude superposition, normalized | 0.194611 | 0.126459 | 0.678929 |
| Level 5 or 6 standard, normalized | 0 | 0 | 1 |
| Red, retaining upstream transmission loss | 0.052902 | 0 | 0.083014 |
| Higher, retaining upstream transmission loss | 0 | 0.002941 | 0.008689 |

Zeros are below the converter resolution of one count in 8,388,607. The vacuum gives zero on all meters. Reducing either incident amplitude by half quarters its accepted power within rounding. Reversing the higher field's d phase leaves its readings fixed. After correcting both ports for their separately measured efficiencies, their readings recover red fractions of **0.20, 0.50 and 0.80** within one part per million for the three held superpositions. Reversing the relative phase of the balanced superposition repeats its two port readings. These are measured intensities of classical or quantum-compatible coherent fields.

At detuning \(d\) the squared response of either filter is \(A(d)=[1+(d/\gamma)^2]^{-3}\). At every spectral value at least one centre is at distance \(\Delta/2\) or greater, where \(\Delta\) is their separation. Dividing both intensities by \(1+A(\Delta/2)\) makes their sum at most the incident intensity. Beyond the optical window edge of eight widths, each filter passes at most \(65^{-3}\) of a normalized input's total power. Thus the measured standard efficiencies above guarantee at least **99.99906%** red-window intensity on the red standard's accepted port and **99.99856%** higher-window intensity on the higher standard's accepted port. The bound uses the fixed receiver response and its measured output power, independently of a pump label.

### 2a, 2b · The accepted fields' spatial energy

On the same balanced exposure, the red port produced spatial gradient and radial codes **233020 and 1798615**. The higher port produced **131075 and 983058**. The phase-reversed and two enriched mixtures repeated all four. A port below the power threshold reports no normalized energy. The earlier energy calibration converts those spatial measurements, relative to the common p reference, into the gaps above. Retaining both the source and analyser losses per original normalized dipole, four higher minus five red instead gives **−0.017700 to −0.016844** chamber units.

The 14 preparations reproduce on complete Level 4 and the bounded Level 202 carrier. On Level 202 each exposure took 164,614 repair payments. Ada and Bea received the eight converter words by their own credits **18,013** and **36,858**. The radial field, source and frequency analyser are supplied instruments. Individual absorptions and deposited energies at the ordinary repair receiver 3432 remain unmeasured on these exposures. [Native receiver and counted work](../README.md) · [Acquisition](acquire.py)

Run `python3 -IBS read.py` to verify the observer books and bounds. Run `python -IB acquire.py` in the reference-law environment to reacquire all exposures.
