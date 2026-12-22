# Axial polarization, winding and the independent phase reading

The [finite-word test](TURN_WORDS.md) extends the doublet result
to arbitrary sequences of the three material turns and tests a
two-particle exchange with full restoration of prices.

**2a · Finite native detector comparison.** Observer 0's carried hand receives a series of actual Duet load turns. Observer 1 reads the hand after an odd transfer. The transverse polarization returns at both \(2\pi\) and \(4\pi\), and the measured relative phase returns with sign \(+1\) at both windings. A selected axial eigenray does acquire a sign \(-1\) after the half-turn. The transverse reading resolves that half-turn. A separately prepared electric link changes the interference phase, independently of the winding.

[Reader](rotation.py) · [Receipt](rotation.json). From `reverse-engineering-reality`, run

```sh
.venv/bin/python -m model.candidate_laws.duet.openwave.rotation
```

This evaluates conditional probabilities on prescribed native settings and positive readiness and preparation branches. Every final work outcome is included in the terminal phase distribution. The earlier branch choices specify the conditional ensemble and the final phase labels used in continuations have positive probability. They are calculated outcomes, with no simulated random frequency estimate. Each branch proceeds through strict cancellation, local face release where necessary and delivery to all twenty homes. No new interaction or altered Duet parameter enters the calculation.

## Preparation and clocks

In the uncharged opening, home 2 holds the vacancy and home 4 the double. Homes 0 and 1 are singles. Home 0 carries the tested ray in the declared five-level energy basis. The reserve at 0 is 37 half-units, at 1 it is 39 and at 2 it is 38. Home 6 has the minimum reserve. The selected load comparisons on seam 0–1 have two ready answers and fair signs giving the requested turn word. Home 0 reads its own number of ready answers after preparation. The actual 1–2 odd comparison moves the vacancy to 1, and the actual 0–1 odd comparison with choice 0 transfers the tested single's hand to 1. Its incoming electric label is zero. The two comparison answers and native work and phase records identify the read at 1 on its own clock. It measures outcome 4 for polarization, and outcomes 0 and 3 for relative phase.

A word with alternating positive and negative signs is the reference for a word of the same length with only positive signs. Both words have the same number of ready readings and the same terminal transport turn. The test uses conditional predictions for the recorded paths. It is a controlled calculation on the frozen law, with no claim about an unconditional freely released ensemble at a rotation deadline.

## Independent polar comparison

The upper doublet has one common store score. Supply the six usual positive and negative polarization preparations in its declared complex two-level basis. With one terminal native phase analyser at receiver 1, use three separate native settings before the terminal transport:

- no added turn,
- one quiet negative turn at 0–6,
- one quiet positive turn at 0–1.

At each setting the difference in outcome-4 probabilities for the opposite rays gives one component of the analysing direction. The finite response matrix has singular values \(1.68158,\ .37172,\ .18466\). This independently calibrated three-direction read recovers a doublet Bloch vector on the supplied preparation dictionary.

Prepare the transverse ray \(e_3\), and apply positive native turns to it on 0–1. Withhold the later polarization answers when calibrating the analysing directions. The reconstructed return probability against the initial ray is

| Native turns | Signed setting sum | Transverse return |
|---:|---:|---:|
| 0 | 0 | 1 |
| 1 | \(\pi/6\) | .933012702 |
| 3 | \(\pi/2\) | .5 |
| 6 | \(\pi\) | 0 |
| 12 | \(2\pi\) | 1 |
| 24 | \(4\pi\) | 1 |

This is the half-angle polarization law \(\cos^2(\theta/2)\) on this analyser, including a full and double winding in the measured internal polarization. There is no independent spatial-angle calibration or angular-momentum standard on these records. The code's doublet and its input rays are supplied. Physical angular momentum and the identification with an electron remain separate premises.

## Relative phase against a matched reference

The triplet level \(e_0\) is a fixed ray of the axial port 1 turn. Prepare \((e_0+\psi)/\sqrt 2\) and \((e_0+i\psi)/\sqrt 2\) on separate copies, where \(\psi\) is either of the supplied axial doublet projector eigenrays. The native terminal analyser at odd receiver 1 mixes \(e_0,e_3\). The differences between its probabilities for answers 0 and 3 on those preparations reconstruct a nonzero complex overlap. Compare the driven and balanced word with matched source marks, matched terminal turn and marginal work reads. The terminal receiving mark has \(n+2\) own ready readings at 1 and the source has \(n+1\) after preparation, for a prefix of \(n\) turns. All amplitudes below are ratios of terminal detector probability contrasts.

| \(\theta\) | Axial projector eigenvalue 0 | Axial projector eigenvalue 1 |
|---:|---:|---:|
| \(\pi\) | +1 | −1 |
| \(2\pi\) | +1 | +1 |
| \(4\pi\) | +1 | +1 |

The half-turn minus on the selected eigenray is observable. The transverse control returns zero at that same half-turn, even though an axial eigenray retains its polarization. A comparison on that one ray alone could mistake a half-turn for a completed rotation.

There is an exact implication for arbitrary signed words on the same axial port. On the upper doublet the declared native turn decomposes as

\[
U_D(\theta)=e^{-i\theta/2}\exp[-i\theta\,\boldsymbol m_1\cdot\boldsymbol\sigma/2].
\]

At \(2\pi\) the determinant-one factor is \(-I_2\), and the prefactor is also \(-1\). Their product is \(+I_2\). At \(4\pi\) both factors are positive. The actual triplet reference \(e_0\) is unchanged by the native turns. Dividing out the prefactor computes a determinant-one comparison as an algebraic diagnostic. Applying its inverse to the carried arm against the triplet reference would need a separately established physical operation. No such operation is used here. The three material port labels at every L0 home are 0, 1 and 5, and none is opposite another. The opposite-port pair of continuously controlled pulses in the [gauge paper's double-cover construction](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L594) is a further operation; its actual implementation by the frozen Duet rule would require evidence.

## Charged link and the same two full windings

In the charge control, start with the vacancy at 0 and double at 4. The earlier 0–1 odd transfer with choice 1 creates the electric report \(e_{01}=+1\). The receiving-single work and native phase-0 outcome prepare the ray \((e_0+e_3)/\sqrt 2\) at 0. The subsequent 1–2 odd transfer moves the vacancy to 2. Use those recorded events as the charge preparation. In the uncharged arm supply the same coherent ray directly at 0, with the reserve preparation specified above. After these respective preparations, source 0 starts at the same reserve, with 0 and 1 single and 2 vacant. The relocation of the vacancy to 1 just before readout supplies the same incoming receiver reserve in both arms. The source and receiver's ready counts start after preparation. Its prior gate and price history are retained as distinct preparations.

At the final transport the electric label is +1 in the charge arm and 0 in the other. The hands receive the native carried link factor \(\exp(i eY/3)\), with \(Y=\operatorname{diag}(1/3,1/3,1/3,-1/2,-1/2)\). The predicted relative phase from this independently recorded seam is \(\exp(-5ie/18)\). To measure its two quadratures with the fixed native analyser, compare two tapes with zero and one additional successful local ready reading at 0 on the native 6→0 empty reserve offer. It leaves the loads, prices and electric report unchanged and contributes the independently specified relative phase \(-\beta\gamma\). The marginal work probabilities independently give the two energy-sector weights. Their visibility and the known strength of the work detector normalize the measured contrast. The two answers then determine the complex phase on the same receiver basis. This phase calibration uses the declared readiness and work instruments, explicitly including their score unit.

| Matched word | Charged/uncharged normalized phase | Charged/uncharged polar response |
|---|---|---|
| Zero turns | .961667 − .274219i | equal |
| 12 positive turns | .961667 − .274219i | equal |
| 24 positive turns | .961667 − .274219i | equal |

The balanced references give exactly the same normalized phase and outcome probabilities as their respective driven word within each electric preparation. The receipt also gives the calculated native work-marginalized phase probabilities and both clock counts. Charging is identifiable from the shared seam and price reports. An integer sum of such link phases cannot by itself supply an exact \(-1\) relative to the reference. It would require \(5k/18\) to equal an odd multiple of \(\pi\) for integer \(k\). This obstruction assumes the same dark triplet ray, axial turns and matched successful clock marks. The terminal work labels differ when the electric credit differs. That change is part of the control, with the detector's declared work effects held fixed.

## Scope of the exclusion

For this native axial comparison on prepared singles followed by the odd transfer, the full-winding sign required in the spin reading is absent. The half-angle polarization and half-turn relative sign survive. A determinant-one mathematical factor with a sign at \(2\pi\), a polarization return on one eigenray and a link-induced phase alone do not fix the physical spin of a transported excitation. The conditional statistics proposition in the [particle paper](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1055) needs an independent spin factor (S1), cancellation of all other rotation factors (S2), the vertex grammar and antisymmetry (S3–S4). Duet's actual comparisons do not here discharge S1 or S2. The candidate spinorial internal code survives as a possible component of a future measurement. This calculation excludes the specific axial winding interferometer, including its genuine polar and electric controls. Noncommuting native paths with an independently identified full spatial turn and exchange interference remain open, as does the independent dipolar response for a magnetic moment. No particle field, mass or rotation calibration is added.
