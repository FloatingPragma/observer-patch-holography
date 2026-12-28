# Can the direction of a free arrival drive two spatial counters after capture?

**Yes, when the capture station reports the incoming door.** Two equal-length free flights enter the same vacancy through different doors. A funded timing signal carries that distinction into the original charged-chamber instrument. With the population dwell held fixed, both spatial counters resolve the direction. Their response at a previously unused grating magnitude, 56, agrees with a forecast from earlier measurements. Ordinary capture followed by a fixed interrogation erases the directional distinction from this receiving channel. [Protocol](PLAN.md) · [Native books and all controls](books.json.gz)

## 1 and 2b · The two entrances and the capture control

Use the cold, prepared bounded Level 202 chart on seed 1499. Only the initial paying side at 3114 differs between the two ordinary flights. One unit is released at fifth source 3472 and runs freely via 3663, 3474, 3665, 3478 and 3295 to 3114. It then traverses either **3291 → 3110 → 2937** or **2941 → 2770 → 2937**. Each nine-payment flight ends in the same vacancy, at 2937's first receipt. Both arrive with mask 16 when the fifth source is live and with zero when muted. Every transfer is paired with the corresponding payee's receipt and payload. Local side labels refer to the two inlets of 2937. The experiment supplies no angle in a reconstructed three-dimensional frame. [Acquisition](acquire.py)

After the mobile surplus has stopped, one further grant at 2937 admits a payment to 2766. When the capture station reads its earlier incoming door, it spends this same grant before or after the independent pilot from 2603. The receiver 2766 reads either payers **2937, 2603** or **2603, 2937** on its credits **1, 2**. Its own two receipts suffice to select the sign of the installed radial grating. The sign map is reversible, and the two gratings act by conjugate phases exp(±iqr). The local funding appointments, grating, chamber p-mode and exterior-population meters are supplied.

With the interrogation held at the same appointment for both inlets, the entire incoming meter record and every population word agree for the two flights. Locally filling 2937 without a flight reproduces that reading. A no-launch control leaves the interrogating unit parked at 2937, so the meter receives only the pilot and returns blank. With the directional report enabled, exchanging its two input wires reverses both signed currents. Disconnecting the grating eliminates the directional contrast. Switching the fifth label on or off preserves every spatial code in each wiring setting.

## 2a · A seventh-kick prediction tested on both spatial instruments

The earlier work readings at magnitudes 8 and 16 bound x = cos(8h), where h is the calibrated radial spacing. The finite nearest-neighbour chamber predicts that the ratio of the initial directional flows at 56 and 8 is sin(7θ)/sin(θ) for θ = 8h. This is 64x⁶ − 80x⁴ + 24x² − 1. Evaluating over the entire calibrated interval gives **−0.74125 to −0.72302**. Both 56 forecasts below use only the old recoil readings and the earlier magnitude-8 currents. The cut-56 measurement propagates the externally prepared p-mode and reads exterior populations independently at the two gates. All sixteen original cut-8 and cut-64 population words agree with the community calibration. [Sealed forecast](forecast.json) · [Original two-cut experiment](../../../../energy_closure/README.md)

| Cut | Forecast for initial current at 56 | Measured, original dwell | Measured, half dwell |
| --- | ---: | ---: | ---: |
| 32 | −0.53294 to −0.51434 | −0.52757 to −0.51996 | −0.52936 to −0.51752 |
| 64 | −1.11324 to −1.08038 | −1.09918 to −1.09157 | −1.10423 to −1.09239 |

These currents are one signed contrast across the two ingress preparations, in exterior-population units per unit chamber time. The finite-hold extrapolation uses the community reader's gain and Hamiltonian norm bound, recalculated at half dwell. The two comparisons use equal holds and gains for both directions. The remote reading resolves the change of sign from outward at 8 to inward at 56. At fixed wiring, the reported 56-to-8 ratio is **−0.74162 to −0.72320** at cut 32 and **−0.73561 to −0.72682** at cut 64.

Independent reader 2935 recovered all four held population words for each direction from paid tickets on its own credits **1, 2 and 3**. Both captures and the pilot precede these readings. On each fresh continuation its first two payers are the meter 2766 and the fixed marker 2764, in either order. Home 3108 closes the observation. Across 192 one-bit continuations from the saved matched preparations the decoded words, ordered by cut and then dwell, are **7,922,432, 7,922,566, 5,222,301, 5,222,582** on the first inlet and **7,922,967, 7,922,834, 5,223,424, 5,223,143** on the other. [Independent decoding](read.py)

The mobile unit supplies its measured direction of incidence. The directional memory at 2937 and the paid report retain it after capture. The choice of radial axis, magnitude 56, grating work, and the spatial response of the bound wave belong to the calibrated receiving apparatus. These results constrain an effective description of the whole measurement chain. The free unit's independent momentum transfer or rest energy still needs a comparison whose value survives changing that receiving coupling.

Run `python3 -B forecast.py`, `python3 -B acquire.py` and `python3 -B read.py` in this directory.
