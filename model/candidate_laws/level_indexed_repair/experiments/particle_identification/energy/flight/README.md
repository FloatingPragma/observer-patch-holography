# Does a free flight carry a phase into the receiving mass meter?

A freely released unit on bounded Level 202 fills a capture station. An independently funded interrogation there produces **one actual payment into a separate meter**. The meter can read a label the unit picked up during a detour. At a fixed reference setting, its measured phase agrees on both flight lengths. Changing only the meter's own dwell shifts that phase by **−0.121104 radians**. This identifies which part of an energy measurement reached the detector from the flight. [Protocol](PLAN.md) · [Native payment books](books.json.gz)

On the signed-target guides a fixed phase-sensitive receiver gives three distinct readings from the same payer. Independent calibration pulses reproduce all three when the target source is off. [Two-return test](returns/README.md)

## 1 and 2b · What actually moved

Use the seed-1499 bounded chart with reversed intake priority. The cold prepared bank has one parked unit at six working stations and vacancies elsewhere. The five ordinary source labels remain installed. The fifth has its standard mute control. The two flight preparations differ in one initial ready side at 3289. No steering or fresh funding takes place between launch and capture. There is exactly one mobile excess. Each paid leg has a matching receiver, payload and door. [Native acquisition](measure.py) · [Independent book checks](check.py)

| Flight | Paid route before capture | 3289’s receipt credits | Fifth label at capture |
| --- | --- | --- | --- |
| Direct | 3108 → 3289 → 3110 → 2937 | 1 | 0 |
| Detour | 3108 → 3289 → 3472 → 3289 → 3110 → 2937 | 1, 2 | 16 when active, 0 when muted |

Home 2937 was vacant. The flight occupies it and stops. The independent interrogator then funds 2937 once. Exactly one payment reaches the initially vacant meter at home 2766, on **its credit 1**. With no launch, the same interrogation merely fills 2937 and 2766 receives nothing. Filling 2937 locally also produces the standard meter input. The flown unit supplies one physically detected unit of occupancy. Once interrogation combines it with another unit, the experiment follows the measured occupation difference across that threshold. The label is a transported native record with no calibration as electric charge.

## 2a and 2b · Can the remote reader distinguish travel phase and receiver dwell?

The meter at 2766 arms the earlier calibrated un-kicked p-mode transducer only when it receives the payment from 2937. It reads a signed quadrature against a local reference. A local controller pays a fixed reserve before or after home 2442’s timing payment according to the result. Home 2446 sends the closing marker. Remote observer 2603 reads the **order of the actual payers** on its own clock. On a positive threshold comparison the three payers are 2766, 2442, 2446 on credits 1, 2, 3. On a negative comparison the first two exchange places. On a blank there are only 2442 and the closing 2446, on credits 1 and 2. [Twenty complete acquisitions](books.json.gz)

The two reserve appointments and the marker between them are supplied by the protocol. The marker source fires at the same stage regardless of the result, and the meter itself selects one reserve appointment. The old energy interval predicts a signal between −0.47390 and −0.45737 of full scale at dwell 4, and between −0.57871 and −0.55951 at dwell 5. The preselected threshold −0.52 separates them. Both dwell units and the radial transducer are supplied calibrations. [Earlier energy interval](../dwell/branches.json)

| Receiving instrument | Direct flight | Detour, label active | Detour, label muted |
| --- | ---: | ---: | ---: |
| Fixed dwell 4 | −3,906,502 | −3,906,502 | −3,906,502 |
| Fixed dwell 5 | −4,774,706 | −4,774,706 | −4,774,706 |
| Increase dwell only on the arriving fifth label | −3,906,502 | −4,774,706 | −3,906,502 |

With the reference locked, the longer route changes the ordinary incident payload where the fifth label is active. It leaves the reported quadrature unchanged. Enabling the label switch gives the remote observer the changed phase response on the detour alone. Reversing the receiver's reference gives **+3,906,502** on either unchanged flight, independently switching the remotely reported sign. Both the detector and its communications can distinguish the proposed change. In the muted controls the full local compact books of 2937, 2766, 2603 and both timing stations agree across paths through closure. The upstream clock and flight books still distinguish the paths.

### A bound from both phase quadratures

Observer 2603 also reconstructed both signed coordinates of the normalized phase response. Before each independent repeat, one converter bit and reference quadrature were enrolled. The arrival admitted that exposure, and the order of the two paid markers gave the enrolled bit. The twenty-four fresh single flights for each word avoid any assumption of repeated quantum measurements on one physical copy. Across the three preparations and two reference settings there were 144 flights. [Registered comparison](QUADRATURE_PLAN.md) · [All remote pages](quadratures.json.gz) · [Reader](quadratures.py)

| Muted single-flight preparation | Sine code at 2603 | Cosine code at 2603 |
| --- | ---: | ---: |
| Direct, dwell 4 | −3,906,502 | 7,423,474 |
| Detour, dwell 4 | −3,906,502 | 7,423,474 |
| Direct, dwell 5 | −4,774,706 | 6,897,167 |

Given a common unit-normalized coherent response, calibrated quadratures and a fixed reference, equal rounded codes put the two analogue coordinates within one code each. Their complex-plane distance is at most √2/G with gain G = 8,388,607. The circular phase difference is therefore at most **2 asin(√2/(2G)) = 1.686 × 10⁻⁷ radians**. Changing only the receiver dwell reconstructs a shift of **−0.12110386 radians**. One extra receipt at 3289 therefore cannot add one chamber dwell unit to the phase *reported by this instrument*.

The exact separation applies to this native input. In the muted arms 2766 receives the same payer, direction, payload, local clock and ticket ordinal. An identically prepared local transducer driven by this ingress must give the same reply through the measured interval. The live tag and the comparator show how a genuine upstream difference can survive and control an independent response. A different excitation, coherent degree of freedom, or later interrogation could expose more. The measured energy parameter belongs to the installed bound p-mode. To identify the released excitation’s rest energy, an independent phase or energy transfer that varies with its own preparation and momentum must survive this receiving-apparatus control.

Run `python3 -B measure.py`, `python3 -B check.py` and `python3 -B quadratures.py` in this directory.
