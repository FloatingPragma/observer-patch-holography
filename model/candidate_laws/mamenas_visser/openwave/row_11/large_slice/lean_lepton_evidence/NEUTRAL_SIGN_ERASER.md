# Neutral phase with a signed partner contrast

A coherent comparison of the two retained exchange signs keeps the original unit charge transfer and outgoing marked tag. On all seven held bookings its accepted neutral returns have Bell fidelity above 0.992 for both prepared marked partners. The crossed orbital pairings have higher charge rates than the matching pairings, with normalized contrast above 0.036. Both bounds have simultaneous 99% coverage. [Replay](neutral_sign_eraser.py) · [Counts and probabilities](neutral-sign-eraser.json)

## Use one setting across the held bookings

Use the archived contacts at owners 7,961,449 and 7,961,444, their reciprocal gateway, and the two mixed-contact SWAP comparisons. The replay checks the original internal and gateway bytes at the first and seven held dates. The neutral launch carries an independent two-line reference. The two co-moving marked partners are separately calibrated orbital references with the same unit charge. Both observers keep gate-phase calibration counts from separate probes. [Pinned route and original retained comparison](NEUTRAL_PARTNER_FIDELITY.md)

Keep the two sign labels coherent up to a supplied terminal analyzer. For recorded-sign alternatives $s,t=\pm1$, the two amplitudes leading to charge gain at port 8 and loss at port 9 are proportional to $t e^{ia_i}+s e^{ib_j}$. Here $a_i$ and $b_j$ are the local calibrated line phases for the neutral label $i$ and marked partner $j$. The analyzer coefficients are $(t-rs)/(2\sqrt{1+r^2})$. The finite signed-sum identity gives an accepted amplitude proportional to $e^{ia_i}-r e^{ib_j}$. The same label projection remains fixed for both marked partners and all held bookings. The setting $r=55/256$ comes from targeting a contrast of one eighth at the first booking and rounding the independently calibrated setting to the supply grid. Each booking uses its co-moving line references and independently measured terminal phase corrections. [Signed combination and matching bound](NeutralSignEraser.lean)

On each offered start keep the terminal label projection, signed charge change and marked tag as one acceptance event. The phase read uses the accepted coincidences for X, Y and Z analyzer settings and retains every refusal. Compare all four joint charge rates with the same orientation, subtracting the summed matching rates from the summed crossed rates and dividing by the four-rate total. This difference removes responses depending on either orbital label alone. The fixed-partner fidelity ceiling applies separately to each partner's two measured rates. The Lean matching bound limits the joint contrast by the larger of those two relative imbalances. [Single-partner fidelity bound](NeutralPartnerFidelity.lean)

## Compare phase with the same accepted rate

For the coherent instrument the exact held contrast ranges from 0.03824 to 0.16703, and the accepted charge event occurs on 15.32% to 17.91% of starts. With one route open the contrast is zero. Copying the sign labels before the analyzer halves every joint rate and preserves the relative contrast, with conditional fidelity below 0.930 in the held banks. Copying the terminal neutral line preserves the full rates and brings fidelity to one half. Two banks use $2^{28}$ simulated starts per setting, with disjoint phase-calibration probes. The retained sign control distinguishes true transfer of the two-line phase from a tag-dependent acceptance rate.

This establishes the coexistence of phase and a matching-dependent signed transfer on the prepared coherent instrument. A flavour identification on the native run requires independently identified charged partners and a native operation supplying the same observable comparison. [Finite charged-current dictionary](../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean) · [OPH flavour premise](../../../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L647)

From the research root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.neutral_sign_eraser
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lean_lepton_evidence/NeutralSignEraser.lean)
```
