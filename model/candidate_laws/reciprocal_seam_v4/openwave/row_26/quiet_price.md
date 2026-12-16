# A transfer current that the exchange prices miss

**Holder 2996 can detect the signed pulse at write four while the joint distribution of the active prices agrees with the blank at every visit through five.** The difference is already visible in the phase of a local transfer at write three. At six a price comparison must see it too.

[Rates](quiet_price.json) · [Native calculation](quiet_price.py) · [Tests](test_quiet_price.py) · [Exact limits on the duration](price_mask.md) · [Four input reports](four_taps.md)

## 2a · One local comparison predicts the motion

Use the same two signed guide pairs and the same [five Level 4 holders](four_taps.md#one-contact). Repeat A and B with starting fluxes +2,−2,+2,−2 on the oriented links 01,23,12,34 in priority order. This is a different allowed preparation under the same law. The [fixed exterior](quiet_price.json) balances each holder. A crossed link changes sign, so every word has the same electric price 16/108. Keep every trial. End separate copies at each count.

After three writes let R be the indicator that the lower lies at index 2 or farther right. S exchanges indices 1 and 2 including the corresponding flux. The Hermitian current \(J=i[R,S]\) has readings 0 and ±1. For each remaining set of letters compare the two placements with the lower on 1 or 2 in the relative ±i basis, with their respective fluxes. In this order the + eigenvector has amplitudes \((1,i)/\sqrt2\). A lower elsewhere gives zero. This is a supplied coherent measurement across the link. It can be calibrated on fresh copies.

The next active turn is \((I+iS)/(1+i)\). The simultaneous turn on 34 leaves R unchanged. For incoming probabilities \(p_1,p_2\), the probability at 2 after the turn is
\[
 p'_2=(p_1+p_2+\langle J\rangle)/2 .
\]
This is also an action derivative. Conjugate S by \(e^{i\phi R}\) as a calculation. Then \(J=-\partial_\phi[g(I-S_\phi)]_{\phi=0}/g\), \(g=\pi/4\). The response uses the slope with respect to the transfer phase. A single active price measures the value.

The two incoming probabilities are unchanged from the blank. The **current** changes by \(2k\beta\), where β is the [mean four-sign product](four_taps.md#two-appointment-settings). The home probability therefore changes by \(k\beta\). Copying the lower position to a pointer at three destroys the relevant off-diagonal entry. The ensuing probability difference is zero. Thus even the inverse-square response on this detector requires a particular coherence.

## Preparations and controls

Each transmitter sends the eigenletter of a chosen axis with eigenvalue given by its own report. Use the first two levels for Z = diag(1,−1,0) and W = X₁₂. D = diag(0,1,−1). On letters a,b define X by real symmetric exchange and \(Y_{ab}=i|a\rangle\langle b|-i|b\rangle\langle a|\). The positive eigenvector for this Y has relative amplitude −i. Write U = Y₂₃, V = Y₁₃ and X = X₁₃. The order of the four axes follows the four input reports.

Draw one setting with probability proportional to the absolute integer shown below. A negative sign reverses one transmitter. This choice is made in advance. **Pool settings without conditioning on the chosen axes.** Neither simultaneous price monitors during motion nor equality conditional on the setting is claimed. The four-report law fixes every proper subset to its blank distribution. These preparations change only the term proportional to β.

| Draw menu | k for return at four | Earliest distinguishing exchange comparison |
|---|---:|---|
| 3 ZZZZ, −WWZZ | 1/256 | Two-sign product at visit 3 |
| 4 UUVV, −UUVX, −8 DZDZ | 3/3328 | Product at visit 5 |
| 4 UUVV, +UUVX, −8 DZDZ | 5/3328 | Product at visit 3 |
| 24 DDZZ, −92 DZDZ, 68 DZZD, −21 UUVX, −48 UVUX, −48 VUXU | 15/77056 | Product at visit 6 |

At a visit measure both commuting exchange signs on fresh copies just before the turn. Their two means and product determine all four joint probabilities. For the first menu the individual means agree through four, while the joint reading distinguishes at three. For the last menu all three comparisons agree through five. The [permutation proof](price_mask.md) shows that the change at visit six in the product of the two signs must equal \(11/4\) times the return change for this last case. Equality of the mean price can persist. Agreement of separate snapshots does not determine the statistics of work over monitored histories.

For the last menu the baseline is .116110361296. With the centred pulse aligned at 1/16, the predicted increase at home is \(1.78066\,10^{-8}\). At 1/8 it is one quarter as large. Errors below \(6.67\,10^{-9}\) per probability separate those distances under the specified calibration. These are numerical expectations.

## 2b · The missing comparison

The current supplies a local mechanism for the movement. Changing only the polarity of one transmitter reverses the movement with all source moments, ranges and early price distributions fixed. The fitted chart alone cannot choose which preparation represents free motion. A gravitational interpretation needs a derivation of how those same sources affect an independently calibrated release, including why different ways of reading the probe agree after calibration.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.quiet_price` from the repository root.
